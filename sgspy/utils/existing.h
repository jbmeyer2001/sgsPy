/******************************************************************************
 *
 * Project: sgs
 * Purpose: generate an access mask using vector and raster datasets
 * Author: Joseph Meyer
 * Date: October, 2025
 *
 ******************************************************************************/

/**
 * @defgroup existing existing
 * @ingroup utils
 */

#pragma once

#include "raster.h"
#include "vector.h"
#include "helper.h"

#include <boost/unordered/unordered_flat_map.hpp>
#include <gdal_priv.h>
#include <ogrsf_frmts.h>
#include <ogr_core.h>

namespace sgs {
namespace existing {

/**
 * @ingroup existing
 * This struct handles existing sample plot points. It has a constructor
 * which takes a GDALVectorWrapper, geotransform, and width of the raster
 * as parameters. 
 *
 * The points are stored within an unordered map. This
 * map can then be checked to see if it contains particular index values.
 */
struct Existing {
	bool used;
	boost::unordered::unordered_flat_map<int64_t, OGRPoint> samples;
	double IGT[6];
	int64_t width;

	/**
	 * Constructor for the Existing struct.
	 *
	 * First, check to ensure the GDALRasterWrapper isn't a null pointer.
	 *
	 * Calculates the inverse geotransform of the given transform, using 
	 * GDAL's inv_geotransform function. 
	 *
	 * Iterates through the features of the input vector. Every feature
	 * must be either a Point or a MultiPoint. Every point is converted
	 * from their x and y coordinates to a single index value, which
	 * is then stored in an unordered map. The existing points are
	 * also added to the output layer.
	 *
	 * The width of the raster is used to calculate this final index value.
	 *
	 * @param GDALVectorWrapper *p_vect
	 * @param double *GT
	 * @param int64_t width
	 * @param OGRLayer *p_samples
	 * @param bool plot
	 * @param std::vector<double>& xCoords
	 * @param std::vector<double>& yCoords
	 */
	Existing(
		vector::GDALVectorWrapper *p_vect,
	       	raster::GDALRasterWrapper *p_rast,	
		double *GT, 
		int64_t width, 
		OGRLayer *p_samples, 
		bool plot,
	       	std::vector<double>& xCoords,
		std::vector<double>& yCoords,
		bool addAllPoints = true) 
	{
		if (!p_vect) {
			this->used = false;
			return;
		}	

		OGRFieldDefn existingField("existing", OFTInteger);
		OGRErr err = p_samples->CreateField(&existingField);
		if (err) {
			throw std::runtime_error("cannot create 'existing' field in output layer.");
		}

		this->width = width;

		std::vector<std::string> layerNames = p_vect->getLayerNames();
		if (layerNames.size() > 1) {
			throw std::runtime_error("the file containing existing sample points must have only a single layer.");
		}

		//check to ensure spatial reference system of raster and vector match
		std::string rastProj = p_rast->getDataset()->GetProjectionRef();
		OGRSpatialReference rastSRS;
		rastSRS.importFromWkt(rastProj.c_str());
		const OGRSpatialReference *p_sampSRS = p_samples->GetSpatialRef();
		if (!rastSRS.IsSame(p_sampSRS)) {
			throw std::runtime_error("existing sample vector and raster do not have the same spatial reference system.");	
		}

		//invert geotransform so we can use IGT to convert from point to indexes
		GDALInvGeoTransform(GT, this->IGT);

		std::string layerName = layerNames[0];
		OGRLayer *p_layer = p_vect->getLayer(layerName);
		helper::Field fieldExistingTrue("existing", 1);

		for (const auto& p_feature : *p_layer) {
			OGRGeometry *p_geometry = p_feature->GetGeometryRef();
			if (!p_geometry) {
				throw std::runtime_error(std::format("an invalid geometry was encountered in the {} layer.", layerName));
			}
			switch (wkbFlatten(p_geometry->getGeometryType())) {
				case OGRwkbGeometryType::wkbPoint: {
					OGRPoint *p_point = p_geometry->toPoint();
					int64_t index = helper::point2index<int64_t>(p_point->getX(), p_point->getY(), IGT, width);
					this->samples.emplace(index, *p_point);
					if (addAllPoints) {
						helper::addPoint(p_point, p_samples, &fieldExistingTrue);
						if (plot) {
							xCoords.push_back(p_point->getX());
							yCoords.push_back(p_point->getY());
						}
					}
					break;
				}
				case OGRwkbGeometryType::wkbMultiPoint: {
					for (const auto& p_point : *p_geometry->toMultiPoint()) {
						int64_t index = helper::point2index<int64_t>(p_point->getX(), p_point->getY(), IGT, width);
						this->samples.emplace(index, *p_point);
						if (addAllPoints) {
							helper::addPoint(p_point, p_samples, &fieldExistingTrue);
							if (plot) {
								xCoords.push_back(p_point->getX());
								yCoords.push_back(p_point->getY());
							}
						}
					}
					break;
				}
				default:
					throw std::runtime_error("the file containing existing sample points must have only Point or MultiPoint geometries.");
			}		
		}

		this->used = true;
	}

	/**
	 * Checker function which converts x and y indices values to a
	 * single index value. If this index is contained in the samples
	 * unordered_map, True is returned, otherwise the result will be 
	 * false.
	 *
	 * This function will be used when determining sample plot placement,
	 * when iterating through an input raster. 
	 *
	 * @param int64_t x
	 * @param int64_t y
	 * @returns bool
	 */
	inline bool
	containsIndex(int64_t x, int64_t y) {
		int64_t index = y * this->width + x;
		return this->samples.find(index) != this->samples.end();	
	}

	 /**
	 * Checker function which converts index values to a single unique int64 
	 * value. If this index is contained in the samples unordered_map, 
	 * True is returned, otherwise the result will be false.
	 *
	 * This function will be used when determining sample plot placement,
	 * when iterating through an input raster. 
	 *
	 * @param helper::Index& index
	 * @returns bool
	 */

	inline bool
	containsIndex(helper::Index& index) {
		int64_t i64_index = static_cast<int64_t>(index.y) * this->width +
							static_cast<int64_t>(index.x);
		return this->samples.find(i64_index) != this->samples.end();
	}

	/**
	 * if the map has already been checked, gets the OGRPoint which
	 * is associated with a particular value.
	 *
	 * @param int64_t x
	 * @param int64_t y
	 * @returns OGRPoint
	 */
	inline OGRPoint
	getPoint(int64_t x, int64_t y) {
		int64_t index = y * this->width + x;
		return this->samples.find(index)->second;
	}

	/**
	 * Checker function which converts x coordinate and y coordinate
	 * values to an index usign the inverse geotransform.
	 *
	 * If this index is contained in the samples unordered_map, True
	 * is returned, otherwise the result will be false.
	 *
	 * @param double xCoord
	 * @param double yCoord
	 * @returns bool
	 */
	inline bool
	containsCoordinates(double xCoord, double yCoord) {
		int64_t index = helper::point2index<int64_t>(xCoord, yCoord, this->IGT, this->width);
		return this->samples.find(index) != this->samples.end();
	}

	/**
	 * Get the number of existing sample points.
	 *
	 * @returns size_t
	 */
	inline size_t
	count() {
		return this->samples.size();
	}
};

} //namespace existing
} //namespace sgs
