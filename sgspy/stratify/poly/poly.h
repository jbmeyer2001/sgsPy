/******************************************************************************
 *
 * Project: sgs
 * Purpose: C++ implementation of raster stratification using quantiles
 * Author: Joseph Meyer
 * Date: June, 2025
 *
 ******************************************************************************/

/**
 * @defgroup poly poly
 * @ingroup stratify
 */

#include "utils/helper.h"
#include "utils/raster.h"
#include "utils/vector.h"

#include "gdal_utils.h"

namespace sgs {
namespace poly {

/**
 * @ingroup poly
 * This function conducts stratification by polygons on the input raster.
 *
 * First, the spatial reference of the input vector is compared to that
 * of the input raster. If they differ, and error is thrown.
 *
 * Next, an output raster dataset is created based on the input values. 
 * The new raster is created to have the same height, width, 
 * geotransform, and projection of the input raster. It may be an
 * in-memory dataset, a VRT dataset, or a dataset corresponding to the
 * user input 'filename' parameter.
 *
 * The Python function which calls this C++ function created an SQL 
 * query which, when ran on the polygon, maps feature values of a
 * particular attribute in a specific layer to stratification values.
 * The GDALRasterize function is called using this SQL query to rasterize
 * the polygon into different stratifications according to the user-
 * defined inputs. One of the parameters to this rasterization function
 * is the output raster dataset created, which has the output of the
 * rasterization written to it's first band.
 *
 * The resulting dataset is then returned as a GDALRasterWrapper object.
 *
 * @param GDALVectorWrapper *p_vector
 * @param GDALRasterWrapper *p_raster
 * @param size_t numStrata
 * @param std::string layerName
 * @param std::string query
 * @param std::string filename
 * @param bool largeRaster
 * @param std::map<std::string, std::string> driverOptions
 *
 * @returns GDALRasterWrapper *
 */
raster::GDALRasterWrapper *poly(
	vector::GDALVectorWrapper *p_vector,
	raster::GDALRasterWrapper *p_raster,
	size_t numStrata,
	std::string layerName,
	std::string query,
	std::string filename,
	std::map<std::string, std::string> driverOptions)
{
	GDALAllRegister();

	bool onDisk = filename != ""; 

	//step 1: get required info from vector and raster objects
	GDALDataset *p_vectorDS = p_vector->getDataset();
	GDALDataset *p_rasterDS = p_raster->getDataset();
	
	int width = p_raster->getWidth();
	int height = p_raster->getHeight();
	double *geotransform = p_raster->getGeotransform();
	std::string projection = std::string(p_rasterDS->GetProjectionRef());

	OGRLayer *p_layer = p_vector->getLayer(layerName);
	if (!p_layer) {
		std::string errmsg = "could not find layer associated with " + layerName;
		throw std::runtime_error(errmsg);
	}
	const OGRSpatialReference *p_layerSrs = p_layer->GetSpatialRef();
	if (!p_layerSrs) {
		throw std::runtime_error("vector layer does not have a projection.");
	}
	if (projection == "") {
		throw std::runtime_error("raster does not have a projection.");
	}
	if (!OGRSpatialReference(projection.c_str()).IsSame(p_layerSrs)) {
		throw std::runtime_error("raster and vector projections don't match.");
	}

	std::vector<helper::RasterBandMetaData> bands(1);
	helper::RasterBandMetaData& band = bands[0];
	helper::setStratBandTypeAndSize(numStrata - 1, &band.type, &band.size);
	p_rasterDS->GetRasterBand(1)->GetBlockSize(&band.xBlockSize, &band.yBlockSize);
	band.name = "strat_" + layerName;

	std::vector<helper::RasterBandMetaData> empty(0);
	bool fullyAllocated = onDisk ? false :
		helper::allocatedWholeBands(height, width, bands, empty);	

	bool isMEMDataset = fullyAllocated && !onDisk;
	bool isVRTDataset = !fullyAllocated && !onDisk;

	std::vector<helper::VRTBandDatasetInfo> VRTBandInfo;

	//step 2: create dataset
	GDALDataset *p_dataset = nullptr;
	if (isMEMDataset) {
		p_dataset = helper::createVirtualDataset("MEM", width, height, geotransform, projection);
		helper::addBandToMEMDataset(p_dataset, band);
	}
	else if (isVRTDataset) {
		p_dataset = helper::createVirtualDataset("VRT", width, height, geotransform, projection);
		helper::createVRTBandDataset(p_dataset, band, VRTBandInfo, driverOptions); 
	}
	else {
		std::string driver;
		std::filesystem::path filepath = filename;
		std::string extension = filepath.extension().string();

		if (extension == ".tif") {
			driver = "Gtiff";
		}
		else {
			throw std::runtime_error("sgs only supports .tif files right now");
		}

		p_dataset = helper::createDataset(filename, driver, width, height, geotransform, projection, bands, false, driverOptions);
	}

	band.p_band->Fill(band.nan);

	//step 4: generate options list for GDALRasterize()
	char ** argv = nullptr;

	//specify the vector attribute to 'strata', which is created by the sql query
	argv = CSLAddString(argv, "-a");
	argv = CSLAddString(argv, "strata");

	//specify sql query
	argv = CSLAddString(argv, "-sql");
	argv = CSLAddString(argv, query.c_str());

	//specify sql dialect
	argv = CSLAddString(argv, "-dialect");
	argv = CSLAddString(argv, "SQLITE");	

	GDALRasterizeOptions *options = GDALRasterizeOptionsNew(argv, nullptr);
	//step 5: rasterize vector to in-memory dataset
	GDALRasterize(
		nullptr,
		!isVRTDataset ? p_dataset : VRTBandInfo[0].p_dataset,
		p_vectorDS,
		options,
		nullptr
	);

	//step 6: free dynamically allocated rasterization options
	GDALRasterizeOptionsFree(options);
	CSLDestroy(argv);	
	
	if (isVRTDataset) {
		GDALClose(VRTBandInfo[0].p_dataset);
		helper::addBandToVRTDataset(p_dataset, band, VRTBandInfo[0]);	
	}

	//step 7: create new GDALRasterWrapper using dataset pointer
	//this dynamically allocated object will be cleaned up by python
	return isMEMDataset ?
		new raster::GDALRasterWrapper(p_dataset, {band.p_buffer}) :
		new raster::GDALRasterWrapper(p_dataset);
}

} //namespace poly
} //namespace sgs
