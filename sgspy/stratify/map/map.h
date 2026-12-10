/******************************************************************************
 *
 * Project: sgs
 * Purpose: C++ implementation of raster stratification mapping
 * Author: Joseph Meyer
 * Date: September, 2025
 *
 ******************************************************************************/

/**
 * @defgroup map
 * @ingroup stratify
 */

#include <boost/asio/thread_pool.hpp>
#include <boost/asio/post.hpp>

#include "utils/raster.h"
#include "utils/helper.h"

namespace sgs {
namespace map {

constexpr int G_I8  =	GDT_Int8;
constexpr int G_I16 = 	GDT_Int16;
constexpr int G_I32 = 	GDT_Int32;

struct Args {
	helper::RasterBandMetaData& sBand;
	helper::RasterBandMetaData& mBand;
	int xValid;
	int yValid;
	int width;
	int maxStrat;
	size_t multiplier;
	void *p_strat;
	void *p_map;

	Args(helper::RasterBandMetaData& sBand,
		 helper::RasterBandMetaData& mBand,
		 int xValid, int yValid, int width, 
		 int maxStrat, size_t multiplier,
		 void *p_strat, void *p_map) :
		 sBand(sBand), mBand(mBand),
		 xValid(xValid), yValid(yValid), width(width),
		 maxStrat(maxStrat), multiplier(multiplier),
		 p_strat(p_strat), p_map(p_map) {}
};

template <typename S, typename M>
void
process(Args& args) {
	M mNan = -1;
	S sNan = static_cast<S>(args.sBand.nan);
	M *p_map = reinterpret_cast<M *>(args.p_map);
	S *p_strat = reinterpret_cast<S *>(args.p_strat);
	
	for (int y = 0; y < args.yValid;  y++) {
		size_t i = static_cast<size_t>(y) * 
				   static_cast<size_t>(args.width);

		for (int x = 0; x < args.xValid; x++) {
			bool isNan = false;
			int mappedStrat = 0;

			S strat = p_strat[i];
			isNan = strat == sNan;
	
			if (!isNan) {
				if (strat >= args.maxStrat) {
					std::string name = args.sBand.p_band->GetDescription();
					std::string errmsg = "the num_strata indicated for band " + name + " is less than or equal to one of the values in that band.";
					throw std::runtime_error(errmsg);
				}

				if (strat < 0) {
					std::string name = args.sBand.p_band->GetDescription();
					std::string errmsg = "a negative strata value of " + std::to_string(strat) + " was found in band " + name + ", and is not marked as a nodata value.";
					throw std::runtime_error(errmsg);
				}

				//update map strat -- replacing branch instruction with simple arithmetic
				p_map[i] = ((p_map[i] == mNan) * mNan) +
						   ((p_map[i] != mNan) * 
							(p_map[i] + p_strat[i] * args.multiplier));
			}
			else {
				p_map[i] = mNan;
			}

			i++;
		}
	}
}

inline void
process(Args& args) {
	switch (args.sBand.type | args.mBand.type << 16) {
	//all possible strat band int8 options
	case (G_I8 | (G_I8 << 16)): process<int8_t, int8_t>(args); break;
	case (G_I8 | (G_I16 << 16)): process<int8_t, int16_t>(args); break;
	case (G_I8 | (G_I32 << 16)): process<int8_t, int32_t>(args); break;

	//all possible strat band int16 options
	case (G_I16 | (G_I16 << 16)): process<int16_t, int16_t>(args); break;
	case (G_I16 | (G_I32 << 16)): process<int16_t, int32_t>(args); break;

	//all possible strat band int32 options
	case (G_I32 | (G_I32 << 16)): process<int32_t, int32_t>(args); break;

	default:
		throw std::runtime_error("invalid combination of strat and map band types.");
	}
}

/**
 * @ingroup map
 * This function maps multiple already stratified rasters into a single 
 * stratificication. Every unique combination of input band stratifications
 * corresponds to a single value in the mapped stratification.
 *
 * Based on the number of bands passed, and the number of stratifications
 * per band, multipliers are determined that will be multiplied by
 * each input band value to get the output band value.
 *
 * For example, if there were 3 stratification rasters passed, each with 5
 * possible stratum, there would be 5^3 or 125 possible mapped stratifications.
 *
 * This function can be thought of in three different sections: the setup,
 * the processing, and the finish/return. During the setup, metadata is
 * acquired for the input raster, and an output datastet is created. During
 * the procssing the input raster is iterated though, either by blocks
 * or with the entire raster in memory, the strata are determined for each
 * pixel and then written to the output dataset. During the finish/return step,
 * a GDALRasterWrapper object is created using the output dataset.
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
 * calculates/writes the strata to the mapped output band.
 *
 * There are two different cases -- whether the entire raster is stored in memory,
 * or whether it must be iterated though by blocks.
 *
 * If the raster is large, it is processed in blocks and splits the raster
 * into groups of blocks to be processed by multiple threads. If the raster
 * bands are in-memory, the entire raster is processed at once.For the large rasters, 
 * the processing starts out by splitting the raster into chunks depending on 
 * the number of threads. A thread is then created for each chunk. 
 * Within each thread, the blocks within it's designated chunk are iterated 
 * through and first read from the input bands, multiplied by their corresponding,
 * multipliers, then the product is written to the output band.
 *
 *
 * CLEANUP:
 * If the output dataset is a VRT dataset, the datasets which represent
 * its band (which has not yet been added as a band) must be added
 * as bands now that they are populated with data and are thus allowed
 * to be added. 
 *
 * If the dataset output band is fully in memory, it is moved to 
 * a vector from its metadata objects to be passed as a parameter
 * to the GDALRasterWrapper constructor (or not if the bands aren't in
 * memory). This GDALRasterWrapper is then returned.
 *
 *
 * @param std::vector<GDALRasterWrapper *> rasters
 * @param std::vector<std::vector<int>> bands
 * @param std::vector<std::vector<float>> strataCounts
 * @param std::string filename
 * @param in threads
 * @param std::map<std::string, std::string> driverOptions,
 * @returns GDALRasterWrapper *pointer to newly created raster mapping
 */
raster::GDALRasterWrapper *map(
	std::vector<raster::GDALRasterWrapper *> rasters,
	std::vector<std::vector<int>> bands,
	std::vector<std::vector<int>> strataCounts,
	std::string filename,
	int threads,
	std::map<std::string, std::string> driverOptions)
{
	GDALAllRegister();

	bool onDisk = filename != "";
	int height = rasters[0]->getHeight();
	int width = rasters[0]->getWidth();
	double *geotransform = rasters[0]->getGeotransform();
	std::string projection = (rasters[0]->getDataset()->GetProjectionRef());
	if (projection == "") {
		throw std::runtime_error("could not get projection from the first raster argument.");
	}

	OGRSpatialReference srs;
	srs.importFromWkt(projection.c_str());

	for (size_t i = 1; i < rasters.size(); i++) {
		if (rasters[i]->getHeight() != height) {
			std::string err = "raster with index " + std::to_string(i) + " has a different height from the raster at index 0.";
			throw std::runtime_error(err);
		}

		if (rasters[i]->getWidth() != width) {
			std::string err = "raster with index " + std::to_string(i) + " has a different width from the raster at index 0.";
			throw std::runtime_error(err);
		}

		double *checkGeotransform = rasters[i]->getGeotransform();
		for (int j = 0; j < 6; j++) {
			if (geotransform[i] != checkGeotransform[i]) {
				std::string err = "raster with index " + std::to_string(i) + " has a different geotransform from the raster at index 0.";
				throw std::runtime_error(err);
			}
		}

		OGRSpatialReference checkSrs;
		checkSrs.importFromWkt(rasters[i]->getDataset()->GetProjectionRef());
		if (!srs.IsSame(&checkSrs)) {
			std::string err = "raster with index " + std::to_string(i) + " has a different projection from the raster at index 0.";
			throw std::runtime_error(err);
		}
	}

	size_t sBandCount = 0;
	for (size_t i; i < bands.size(); i++) {
		sBandCount += bands[i].size();
	}	
	std::vector<helper::RasterBandMetaData> sBands(sBandCount);
	std::vector<int> numStrataPerBand;	
	
	std::vector<helper::VRTBandDatasetInfo> VRTBandInfo(1);
	std::vector<std::mutex> stratDatasetMutexes(rasters.size());
	
	std::vector<helper::RasterBandMetaData> mBands(1);
	helper::RasterBandMetaData& mBand = mBands[0];
	std::mutex mBandMutex;

	//step 1 iterate through bands populating rasterBands and bandStratMultiplier objects
	size_t sbi = 0; //strat band index
	std::vector<size_t> multipliers(1, 1);
	for (size_t i = 0; i < rasters.size(); i++) {
		raster::GDALRasterWrapper *p_raster = rasters[i];

		for (size_t j = 0; j < bands[i].size(); j++) {
			p_raster->fillRasterBandMetaData(bands[i][j], sBands[sbi]);
			sBands[sbi].p_mutex = &stratDatasetMutexes[i];

			if (sBands[sbi].type != GDT_Int8 && 
				sBands[sbi].type != GDT_Int16 &&
				sBands[sbi].type != GDT_Int32) {

				helper::printTypeWarningsForInt32Conversion(sBands[sbi].type);
				sBands[sbi].type = GDT_Int32;
				sBands[sbi].size = sizeof(int);
			}
			sbi++;

			int strataCount = strataCounts[i][j];
			numStrataPerBand.push_back(strataCount);
			multipliers.push_back(multipliers.back() * strataCount);
		}
	}

	size_t maxStrata = multipliers.back();
	multipliers.pop_back();
	
	helper::setStratBandTypeAndSize(maxStrata, &mBand.type, &mBand.size);
	mBand.name = "strat_map";
	mBand.xBlockSize = sBands[0].xBlockSize;
	mBand.yBlockSize = sBands[0].yBlockSize;
	mBand.p_mutex = &mBandMutex;

	bool fullyAllocated = onDisk ? false :
		helper::allocatedWholeBands(height, width, sBands, mBands);

	bool isMEMDataset = fullyAllocated && !onDisk;
	bool isVRTDataset = !fullyAllocated && !onDisk;

	GDALDataset *p_dataset = nullptr;
	if (isMEMDataset) {
		p_dataset = helper::createVirtualDataset("MEM", width, height, 
												 geotransform, projection);
		helper::addBandToMEMDataset(p_dataset, mBand);
	}
	else if (isVRTDataset) {
		p_dataset = helper::createVirtualDataset("VRT", width, height, 
												 geotransform, projection);
		helper::createVRTBandDataset(p_dataset, mBand, VRTBandInfo, driverOptions);
	}
	else {
		std::filesystem::path filepath = filename;
		std::string extension = filepath.extension().string();

		std::string driver;
		if (extension == ".tif") {
			driver = "Gtiff";
		}
		else {
			throw std::runtime_error("sgs only supports .tif files right now");
		}
	
		bool useTiles = mBand.xBlockSize != width &&
						mBand.yBlockSize != height;

		p_dataset = helper::createDataset(filename, driver, width, height, geotransform, 
						  				  projection, mBands, useTiles, driverOptions);
	}

	int xBlockSize = sBands[0].xBlockSize;
	int yBlockSize = sBands[0].yBlockSize;

	int xBlocks = (width + xBlockSize - 1) / xBlockSize;
	int yBlocks = (height + yBlockSize - 1) / yBlockSize;

	int chunkSize = yBlocks / threads;
	chunkSize = chunkSize == 0 ? yBlocks : chunkSize;

	pybind11::gil_scoped_acquire acquire;
	boost::asio::thread_pool pool(threads);

	for (int yBlockStart = 0; yBlockStart < yBlocks; yBlockStart += chunkSize) {
		int yBlockEnd = std::min(yBlocks, yBlockStart + chunkSize);

		boost::asio::post(pool, [&sBands, &mBand, fullyAllocated, xBlockSize,
								 yBlockSize, yBlockStart, yBlockEnd, xBlocks,
								 &numStrataPerBand, &multipliers, width] {
		
		if (fullyAllocated) {
			//if all data in memory, process the chunk in blocks without
			//reading from or writing to disk
				
			//we are processing in blocks here as opposed to all at once
			//to make use of cache locality -- we need to read and write
			//the map band multiple times. We want to do ALL of those 
			//read/write instructions before that map band chunk gets
			//flushed from the cache.

			//get the number of pixels in the GDAL block for this data type
			//we have to read it in strips though, because the data is NOT
			//stored as square blocks in memory.
			
			size_t starti = static_cast<size_t>(yBlockStart) *
							static_cast<size_t>(yBlockSize) *
							static_cast<size_t>(width);

			size_t endi = static_cast<size_t>(yBlockEnd) *
						  static_cast<size_t>(yBlockSize) *
						  static_cast<size_t>(width);

			size_t blockSize = static_cast<size_t>(xBlockSize) *
							   static_cast<size_t>(yBlockSize);

			for (size_t i = starti; i < endi; i+= blockSize) {
				int yValid = 1;
				int xValid = static_cast<int>(std::min(blockSize, endi - i));

				for (size_t b = 0; b < sBands.size(); b++) {
					void *sBufferStart = reinterpret_cast<void *>(
						reinterpret_cast<size_t>(sBands[b].p_buffer) +
						(i * sBands[b].size));
					void *mBufferStart = reinterpret_cast<void *>(
						reinterpret_cast<size_t>(mBand.p_buffer) +
						(i * mBand.size));

					Args args(sBands[b], mBand, xValid, yValid, width, 
							  numStrataPerBand[b], multipliers[b],
							  sBufferStart, mBufferStart);
							   
					process(args);
				}
			}
		}
		else {
			void *p_map = VSIMalloc3(xBlockSize, yBlockSize, mBand.size);
			std::vector<void *> sBuffers(sBands.size());
			for (size_t b = 0; b < sBands.size(); b++) {
				sBuffers[b] = VSIMalloc3(xBlockSize, yBlockSize, sBands[b].size);
			}

			for (int yBlock = yBlockStart; yBlock < yBlockEnd; yBlock++) {
				for (int xBlock = 0; xBlock < xBlocks; xBlock++) {
					int xValid, yValid;

					//get xValid and yValid
					sBands[0].p_mutex->lock();
					sBands[0].p_band->GetActualBlockSize(xBlock, yBlock, &xValid, &yValid);
					sBands[0].p_mutex->unlock();

					//set p_map to all zeros
					std::memset(p_map, 0, xBlockSize * yBlockSize * mBand.size);

					for (size_t b = 0; b < sBands.size(); b++) {
						//initialize args with current band
						Args args(sBands[b], mBand, xValid, yValid, width, 
								  numStrataPerBand[b], multipliers[b],
								  sBuffers[b], p_map);

						//read data into p_strat
						helper::rasterBandIO(sBands[b], args.p_strat, xBlockSize,
											 yBlockSize, xBlock, yBlock, 
											 xValid, yValid, true);

						//process the block
						process(args);
					}

					//write the data from p_map
					helper::rasterBandIO(mBand, p_map, xBlockSize, yBlockSize,
										 xBlock, yBlock, xValid, yValid, false);
				}
			}

			VSIFree(p_map);
			for (size_t b = 0; b < sBands.size(); b++) {
				VSIFree(sBuffers[b]);
			}
		}
		});
	}
		
	pool.join();
	pybind11::gil_scoped_release release;
	
	//close and add VRT sub dataset as band
	if (isVRTDataset) {
		GDALClose(VRTBandInfo[0].p_dataset);
		helper::addBandToVRTDataset(p_dataset, mBand, VRTBandInfo[0]);
	}

	return fullyAllocated ?
		new raster::GDALRasterWrapper(p_dataset, {mBand.p_buffer}) :
		new raster::GDALRasterWrapper(p_dataset);
}

} //namespace map
} //namespace sgs
