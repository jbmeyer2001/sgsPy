/******************************************************************************
 *
 * Project: sgs
 * Purpose: C++ implementation of raster stratification using breaks
 * Author: Joseph Meyer
 * Date: October, 2026
 *
 ******************************************************************************/

/**
 * @defgroup breaks breaks
 * @ingroup stratify
 */

#include <iostream>

#include <boost/asio/thread_pool.hpp>
#include <boost/asio/post.hpp>

#include "utils/raster.h"
#include "utils/helper.h"
#include "utils/stratify.h"

namespace sgs {
namespace breaks {

/**
 * @ingroup breaks
 * This function stratifies a given raster using user-defined breaks.
 * The breaks are provided as a vector of doubles for each band specified
 * in the input dataset.
 *
 * The function can be run on a single raster band or multiple raster bands,
 * and the user may pass the map variable to combine the stratification of
 * multiple raster bands.
 *
 * The function can be thought of in three different sections: the setup,
 * the processing, and the finish/return. During the setup, metadata is aquired
 * for the input raster, and an output dataset is created which depends
 * on user-given parameters and the input raster. During the processing
 * the input raster is iterated through, either by blocks or with the
 * entire raster in memory, the strata are determined for each pixel and
 * then written to the output dataset. During the finish/return step, a
 * GDALRasterWrapper object is created using the output dataset. 
 *
 *
 * SETUP:
 * the data structures holding metadata are initialized and it is determined
 * whether the raster is a virtual raster or not, and if it is a virtual
 * raster whether it is fully in-memory or whether it must be stored on disk.
 * 
 * If the user provides an output filename, the dataset will not be a virtual dataset
 * instead it will be associated with the filename. If the user does not provide
 * an output filename then a virtual dataset driver will be used. In the case
 * of a large raster (whether or not the raster is large enough for this is calculated 
 * and passed by Python side of application), the dataset will be VRT. If the
 * package is comfortable fitting the entire raster in memory an in-memory
 * dataset will be used.
 * 
 * The input raster bands are iterated through, metadata is stored on them, and
 * bands are created for the output dataset. In the case of a VRT dataset, each
 * band is a complete dataset itself which must be added after it has been written to. 
 * In the case of a MEM dataset, the bands must be aquired from the input raster. Both MEM
 * and VRT support the AddBand function, and support bands with different types,
 * so the bands are dynamically added while iterating through the input raster
 * bands. Non virtual formats require the data types to be known at dataset initialization
 * and don't support the AddBand function, so the dataset must be created
 * after iterating through the input bands.
 *
 *
 * PROCESSING:
 * the processing section iterates through every pixel in every input band, and 
 * calculates/writes the strata to the corresponding output band.
 *
 * There are four different cases dealing with whether or not the entire raster
 * band is allocated in memory (the largeRaster variable is false), and whether
 * or not the values of each band should be mapped to an extra output raster
 * band.
 *
 * If the raster is large, it is processed in blocks and splits the raster
 * into groups of blocks to be processed by multiple threads. If the raster
 * bands are in-memory, the entire raster is processed at once. The mapped
 * rasters store information on an extra output raster band, the output
 * values of which are determined as a function of all other output raster
 * bands. The multipliers vector stores the information for this.
 *
 * For the large rasters, the processing starts out by splitting the raster
 * into chunks depending on the number of threads. A thread is then created
 * for each chunk. Within each thread, the blocks within it's designated
 * chunk are iterated through and first read from the input bands, processed,
 * then written to the output bands. In the case of a mapped raster all of the
 * bands are iterated alongside eachother so that the intermediate mapping
 * calculations don't have to be written then read again. In the case of a non
 * mapped raster, each band is processed sequentially.
 *
 * CLEANUP:
 * If the output dataset is a VRT dataset, the datasets which represent
 * its bands (that have not yet been added as bands) must be added
 * as bands now that they are populated with data and are thus allowed
 * to be added. 
 *
 * If the dataset output bands are fully in memory, they are moved to 
 * a vector from their metadata objects to be passed as a parameter
 * to the GDALRasterWrapper constructor (or not if the bands aren't in
 * memory). This GDALRasterWrapper is then returned.
 *
 * @param GDALRasterWrapper *p_raster
 * @param std::map<int, std::vector<double>>breaks
 * @param bool map
 * @param std::string filename
 * @param bool largeRaster
 * @param int threads
 * @param std::string tempFolder
 * @param std::map<std::string, std::string> driverOptions
 * @returns GDALRasterWrapper *
 */
raster::GDALRasterWrapper *breaks(
	raster::GDALRasterWrapper *p_raster,
	std::map<int, std::vector<double>> breaks,
	bool map,
	std::string filename,
	int threads,
	std::map<std::string, std::string> driverOptions)
{
	GDALAllRegister();

	int height = p_raster->getHeight();
	int width = p_raster->getWidth();
	double *geotransform = p_raster->getGeotransform();
	std::string projection = std::string(p_raster->getDataset()->GetProjectionRef());

	GDALDataset *p_dataset = nullptr;

	size_t bandCount = breaks.size();
	std::vector<std::vector<double>> bandBreaks;
	std::vector<std::string> bandNames = p_raster->getBands();
	
	std::vector<helper::RasterBandMetaData> dBands(bandCount);
	std::vector<helper::RasterBandMetaData> sBands(bandCount);
	helper::RasterBandMetaData mBand;
	std::vector<helper::VRTBandDatasetInfo> VRTBandInfo;

	std::mutex dBandMutex;
	std::mutex sBandMutex;

	bool onDisk = filename != "";

	GDALDataType stratPixelType = GDT_Int8;
	size_t stratPixelSize = sizeof(uint8_t);
	
	//allocate, read, and initialize raster data and breaks information
	size_t i = 0;
	for (auto const& [key, val] : breaks) {
		//get and store metadata from input raster band
		p_raster->fillRasterBandMetaData(key, dBands[i]);
		dBands[i].p_mutex = &dBandMutex;

		//sort and add band breaks vector
		std::vector<double> valCopy = val; //have to create copy to alter the band breaks in iteration loop
		std::sort(valCopy.begin(), valCopy.end());
		bandBreaks.push_back(valCopy);
		
		//update metadata of new strat raster
		size_t maxStrata = val.size() + 1;
		helper::setStratBandTypeAndSize(maxStrata, &sBands[i].type, &sBands[i].size);
		sBands[i].type = sBands[i].type;
		sBands[i].size = sBands[i].size;
		sBands[i].name = "strat_" + bandNames[key];
		sBands[i].xBlockSize = map ? dBands[0].xBlockSize : dBands[i].xBlockSize;
		sBands[i].yBlockSize = map ? dBands[0].yBlockSize : dBands[i].yBlockSize;
		sBands[i].p_mutex = &sBandMutex; //overwritten if VRT dataset

		//if writing to file on disk, ensure type and size are the largest any single band requires
		if (stratPixelSize < sBands[i].size) {
			stratPixelSize = sBands[i].size;
			stratPixelType = sBands[i].type;
		}

		i++;
	}

	//set multipliers if mapped stratification	
	std::vector<size_t> multipliers(breaks.size(), 1);
	if (map) {
		//determine the stratification band index multipliers of the mapped band
		for (size_t i = 0; i < bandCount - 1; i++) {
			multipliers[i + 1] = multipliers[i] * (bandBreaks[i].size() + 1);
		}

		//update info of new strat raster map band
		mBand.name = "strat_map";
		mBand.xBlockSize = dBands[0].xBlockSize;
		mBand.yBlockSize = dBands[0].yBlockSize;
		mBand.p_mutex = &sBandMutex; //overwritten if VRT dataset
		size_t maxStrata = multipliers.back() * (bandBreaks.back().size() + 1);
		helper::setStratBandTypeAndSize(maxStrata, &mBand.type, &mBand.size);

		//type and size must be the same for all bands in an output file because of
		//restrictions on GeoTiff files which aren't restricted in virtual types
		if (onDisk && stratPixelSize < mBand.size) {
			stratPixelType = mBand.type;
			stratPixelSize = mBand.size;
		}
	}	

	//if on disk (geotif), all bands of the raster MUST have the same type
	//which is not a requirement of virtual file types.
	if (onDisk) {
		for (size_t b = 0; b < sBands.size(); b++) {
			sBands[b].type = stratPixelType;
			sBands[b].size = stratPixelSize;
		}
	}

	//ensure the map band is counted/allocated. But remove the 
	//map band from the end of the sBands vector before continuing
	if (map) {
		sBands.push_back(mBand);
	}	
	bool fullyAllocated = onDisk ? false : 
		helper::allocatedWholeBands(height, width, dBands, sBands);
	if (map) {
		sBands.pop_back();
	}

	bool isMEMDataset = fullyAllocated && !onDisk;
	bool isVRTDataset = !fullyAllocated && !onDisk;
	
	//construct mutexes for each VRT band dataset if required
	std::vector<std::mutex> sBandMutexes(isVRTDataset * (bandCount + map));

	if (isMEMDataset) {
		p_dataset = helper::createVirtualDataset("MEM", width, height, geotransform, projection);

		for (helper::RasterBandMetaData& band : sBands) {
			helper::addBandToMEMDataset(p_dataset, band);
		}
	}
	else if (isVRTDataset) {
		p_dataset = helper::createVirtualDataset("VRT", width, height, geotransform, projection);

		for (size_t i = 0; i < sBands.size(); i++) {
			helper::createVRTBandDataset(p_dataset, sBands[i], VRTBandInfo, driverOptions);
			sBands[i].p_mutex = &sBandMutexes[i];
		}
	}
	else {
		std::filesystem::path filepath = filename;
		std::string extension = filepath.extension().string();
		std::string driver;

		if (extension == ".tif") {
			driver = "Gtiff";
		}
		else {
			throw std::runtime_error("sgs only supports .tif files right now.");
		}

		int xBlockSize = sBands[0].xBlockSize;
		int yBlockSize = sBands[0].yBlockSize;
		bool useTiles = xBlockSize != width &&
				yBlockSize != height;

		p_dataset = helper::createDataset(
			filename,
			driver,
			width,
			height,
			geotransform,
			projection,
			sBands,
			useTiles,
			driverOptions
		);
	}

	//stratify the raster using a helper function
	stratify(dBands, sBands, mBand, height, width, bandBreaks,
			 multipliers, fullyAllocated, map, threads);

	//clean up bands which are not owned by an instance of GDALRasterWrapper
	if (fullyAllocated) {
		for (helper::RasterBandMetaData& band : dBands) {
			if (!band.bufferOwnedByGDALRasterWrapper) {
				VSIFree(band.p_buffer);
			}
		}
	}

	//close and add all of the VRT sub datasets as bands
	if (isVRTDataset) {
		for (size_t band = 0; band < VRTBandInfo.size(); band++) {
			GDALClose(VRTBandInfo[band].p_dataset);
			helper::addBandToVRTDataset(p_dataset, sBands[band], VRTBandInfo[band]);
		}
	}

	//if the strat bands are in memory, populate a vector of their pointers for
	//GDALRasterWrapper creation
	std::vector<void *> buffers(sBands.size());
	if (fullyAllocated) {
		for (size_t b = 0; b < sBands.size(); b++) {
			buffers[b] = sBands[b].p_buffer;
		}
	}

	return fullyAllocated ?
	    new raster::GDALRasterWrapper(p_dataset, buffers) :
		new raster::GDALRasterWrapper(p_dataset);

}

} //namespace breaks
} //namespace sgs
