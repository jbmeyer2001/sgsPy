/******************************************************************************
 *
 * Project: sgs
 * Purpose: C++ implementation of raster stratification using breaks
 * Author: Joseph Meyer
 * Date: October, 2026
 *
 ******************************************************************************/


namespace sgs {

constexpr int G_I8 =	GDT_Int8;
constexpr int G_I16 = 	GDT_Int16;
constexpr int G_I32 = 	GDT_Int32;
constexpr int G_UI16 = 	GDT_UInt16;
constexpr int G_UI32 = 	GDT_UInt32;
constexpr int G_F32 = 	GDT_Float32;
constexpr int G_F64 =	GDT_Float64;

template<typename D>
inline D
typeSafeDoubleConversion(GDALDataType type, double val) {
	D retval = 0;
	switch (type) {
		case G_F32:
		case G_F64:
			retval = static_cast<D>(val);
			break;
		case G_I8:
		case G_I16:
		case G_I32:
			retval = static_cast<D>(std::ceil(val));
			break;
		case G_UI16:
		case G_UI32:
			retval = static_cast<D>(std::max(0.0, std::ceil(val)));
			break;
		default:
			throw std::runtime_error("incompatible data band type. This is a bug.");
	}
	return retval;
}

template <typename D>
void
fillBreaksTypeSafe(GDALDataType type,
				   std::vector<double>& dblBreaks,
				   std::vector<D>& dBreaks)
{
	for (size_t b = 0; b < dblBreaks.size(); b++) {
		dBreaks[b] = getTypeSafeDoubleConversion<D>(type, dblBreaks[b]);
	}
}

/**
 * @ingroup stratify
 * This struct streamlines the argument passing syntax
 * to stratify() when there is a mapped band.
 */
struct MapArgs {
	helper::RasterBandMetaData& dBand;
	helper::RasterBandMetaData& sBand;
	helper::RasterBandMetaData& mBand;
	void *p_data;
	void *p_strat;
	void *p_map;
	int width;
	std::vector<double>& breaks;
	size_t multiplier;
	int yValid;
	int xValid;
	
	MapArgs(helper::rasterBandMetaData& dBand,
		helper::rasterBandMetaData& sBand,
		helper::rasterBandMetaData& mBand,
		void *p_data, void *p_strat, void *p_map,
		int width, std::vector<double>& breaks,
		size_t multiplier, int yValid, int xValid) :
		dBand(dBand), sBand(sBand), mBand(mBand),
	    p_data(p_data), p_strat(p_strat), p_map(p_map),
		width(width), breaks(breaks), multiplier(multiplier),
	    yValid(yValid), xValid(xValid) {}
};

template <D, S, M>
void
process(MapArgs& args)
{
	S sNan = -1;
	M mNan = -1;
	D dNan = typeSafeDoubleConversion(args.dBand.type, args.dBand.nan);
	std::vector<D> breaks(args.breaks.size());
	fillBreaksTypeSafe(args.dBand.type, args.breaks, breaks);

	D *p_data = reinterpret_cast<D *>(args.p_data);
	S *p_strat = reinterpret_cast<S *>(args.p_strat);
	M *p_map = reinterpret_cast<M *>(args.p_map);

	for (int y = 0; y < args.yValid; y++) {
		size_t i = static_cast<size_t>(y) * 
				   static_cast<size_t>(args.width);

		for (int x = 0; x < args.xValid; x++) {
			D val = p_data[i];
			bool isNan = std::isnan(val) || val == dNan;
				
			if (!isNan) {
				auto it = std::lower_bound(breaks.begin(), breaks.end(), val);
				size_t strat = (it == breaks.end()) ?
					breaks.size() :
					std::distance(breaks.begin(), it);
				p_strat[i] = static_cast<S>(strat);
					
				//update map strat -- replacing branch instruction with simple arithmetic
				p_map[i] = ((p_map[i] == mNan) * mNan) + 
						   ((p_map[i] != mNan) * (p_map[i] + p_strat[i] * args.multiplier));
			}
			else {
				args.p_strat[i] = sNan;
				args.p_map[i] = mNan;
			}	
			i++;	
		}
	}
}

void
process(MapArgs& args) {
	switch (args.dBand.type | 
		   (args.sBand.type << 10) | 
		   (args.mBand.type << 20)) 
	{
	//all possible data band int8 options
	case (G_I8 | (G_I8 << 10) | (G_I8 << 20)): 
		process<int8_t, int8_t, int8_t>(args); break;
	case (G_I8 | (G_I8 << 10) | (G_I16 << 20)): 
		process<int8_t, int8_t, int16_t>(args); break;
	case (G_I8 | (G_I8 << 10) | (G_I32 << 20)): 
		process<int8_t, int8_t, int32_t>(args); break;
	case (G_I8 | (G_I16 << 10) | (G_I16 << 20)): 
		process<int8_t, int16_t, int16_t>(args); break;
	case (G_I8 | (G_I16 << 10) | (G_I32 << 20)): 
		process<int8_t, int16_t, int32_t>(args); break;
	case (G_I8 | (G_I32 << 10) | (G_I32 << 20)): 
		process<int8_t, int32_t, int32_t>(args); break;

	//all possible data band int16 options
	case (G_I16 | (G_I8 << 10) | (G_I8 << 20)): 
		process<int16_t, int8_t, int8_t>(args); break;
	case (G_I16 | (G_I8 << 10) | (G_I16 << 20)): 
		process<int16_t, int8_t, int16_t>(args); break;
	case (G_I16 | (G_I8 << 10) | (G_I32 << 20)): 
		process<int16_t, int8_t, int32_t>(args); break;
	case (G_I16 | (G_I16 << 10) | (G_I16 << 20)): 
		process<int16_t, int16_t, int16_t>(args); break;
	case (G_I16 | (G_I16 << 10) | (G_I32 << 20)): 
		process<int16_t, int16_t, int32_t>(args); break;
	case (G_I16 | (G_I32 << 10) | (G_I32 << 20)): 
		process<int16_t, int32_t, int32_t>(args); break;

	//all possible data band int32 options
	case (G_I32 | (G_I8 << 10) | (G_I8 << 20)): 
		process<int32_t, int8_t, int8_t>(args); break;
	case (G_I32 | (G_I8 << 10) | (G_I16 << 20)): 
		process<int32_t, int8_t, int16_t>(args); break;
	case (G_I32 | (G_I8 << 10) | (G_I32 << 20)): 
		process<int32_t, int8_t, int32_t>(args); break;
	case (G_I32 | (G_I16 << 10) | (G_I16 << 20)): 
		process<int32_t, int16_t, int16_t>(args); break;
	case (G_I32 | (G_I16 << 10) | (G_I32 << 20)): 
		process<int32_t, int16_t, int32_t>(args); break;
	case (G_I32 | (G_I32 << 10) | (G_I32 << 20)): 
		process<int32_t, int32_t, int32_t>(args); break;

	//all possible data band uint16 options
	case (G_UI16 | (G_I8 << 10) | (G_I8 << 20)): 
		process<uint16_t, int8_t, int8_t>(args); break;
	case (G_UI16 | (G_I8 << 10) | (G_I16 << 20)): 
		process<uint16_t, int8_t, int16_t>(args); break;
	case (G_UI16 | (G_I8 << 10) | (G_I32 << 20)): 
		process<uint16_t, int8_t, int32_t>(args); break;
	case (G_UI16 | (G_I16 << 10) | (G_I16 << 20)): 
		process<uint16_t, int16_t, int16_t>(args); break;
	case (G_UI16 | (G_I16 << 10) | (G_I32 << 20)): 
		process<uint16_t, int16_t, int32_t>(args); break;
	case (G_UI16 | (G_I32 << 10) | (G_I32 << 20)): 
		process<uint16_t, int32_t, int32_t>(args); break;

	//all possible data band uint32 options
	case (G_UI32 | (G_I8 << 10) | (G_I8 << 20)): 
		process<uint32_t, int8_t, int8_t>(args); break;
	case (G_UI32 | (G_I8 << 10) | (G_I16 << 20)): 
		process<uint32_t, int8_t, int16_t>(args); break;
	case (G_UI32 | (G_I8 << 10) | (G_I32 << 20)): 
		process<uint32_t, int8_t, int32_t>(args); break;
	case (G_UI32 | (G_I16 << 10) | (G_I16 << 20)): 
		process<uint32_t, int16_t, int16_t>(args); break;
	case (G_UI32 | (G_I16 << 10) | (G_I32 << 20)): 
		process<uint32_t, int16_t, int32_t>(args); break;
	case (G_UI32 | (G_I32 << 10) | (G_I32 << 20)): 
		process<uint32_t, int32_t, int32_t>(args); break;

	//all possible data band float32 options
	case (G_F32 | (G_I8 << 10) | (G_I8 << 20)): 
		process<float, int8_t, int8_t>(args); break;
	case (G_F32 | (G_I8 << 10) | (G_I16 << 20)): 
		process<float, int8_t, int16_t>(args); break;
	case (G_F32 | (G_I8 << 10) | (G_I32 << 20)): 
		process<float, int8_t, int32_t>(args); break;
	case (G_F32 | (G_I16 << 10) | (G_I16 << 20)): 
		process<float, int16_t, int16_t>(args); break;
	case (G_F32 | (G_I16 << 10) | (G_I32 << 20)): 
		process<float, int16_t, int32_t>(args); break;
	case (G_F32 | (G_I32 << 10) | (G_I32 << 20)): 
		process<float, int32_t, int32_t>(args); break;

	//all possible data band float364 options
	case (G_F64 | (G_I8 << 10) | (G_I8 << 20)): 
		process<double, int8_t, int8_t>(args); break;
	case (G_F64 | (G_I8 << 10) | (G_I16 << 20)): 
		process<double, int8_t, int16_t>(args); break;
	case (G_F64 | (G_I8 << 10) | (G_I32 << 20)): 
		process<double, int8_t, int32_t>(args); break;
	case (G_F64 | (G_I16 << 10) | (G_I16 << 20)): 
		process<double, int16_t, int16_t>(args); break;
	case (G_F64 | (G_I16 << 10) | (G_I32 << 20)): 
		process<double, int16_t, int32_t>(args); break;
	case (G_F64 | (G_I32 << 10) | (G_I32 << 20)): 
		process<double, int32_t, int32_t>(args); break;
						
	default: 
		throw std::runtime_error("invalid combination of data, strat, & map band types.");
	}	
}

/**
 * @ingroup stratify
 * This struct streamlines the argument passing syntax
 * to process().
 */
struct Args {
	int yValid;
	int xValid;
	int width;
	void *p_data;
	void *p_strat;
	std::vector<double>& breaks;
	helper::RasterBandMetaData& dBand;

	Args(int yValid, int xValid, int width,
		 void *p_data, void *p_strat,
		 std::vector<double>& breaks,
		 helper::RasterBandMetaData& dBand,
		 helper::RasterBandMetaData& sBand) :
	     yValid(yValid), xValid(xValid), width(width),
		 p_data(p_data), p_strat(p_strat), 
		 breaks(breaks), dBand(dBand), sBand(sBand) {}
};

template <D, S>
void
process(Args& args)
{
	S sNan = -1;
	D dNan = typeSafeDoubleConversion(args.dBand.type, args.dBand.nan); 
	std::vector<D> breaks(args.breaks.size());
	fillBreaksTypeSafe(args.dBand.type, args.breaks, breaks);

	D *p_data = reinterpret_cast<D *>(args.p_data);
	S *p_strat = reinterpret_cast<S *>(args.p_strat);

	for (int y = 0; y < args.yValid; y++) {
		size_t i = static_cast<size_t>(y) * 
				   static_cast<size_t>(args.width);

		for (int x = 0; x < args.xValid; x++) {
			D val = p_data[i];
			bool isNan = std::isnan(val) || val == dNan;

			if (!isNan) {
				auto it = std::lower_bound(breaks.begin(),
					breaks.end(),
					val);
				size_t strat = (it == breaks.end()) ?
					breaks.size() :
					std::distance(breaks.begin(), it);
				p_strat[i] = static_cast<S>(strat);
			}
			else {
				p_strat[i] = sNan;
			}
			i++;
		}
	}
}

inline void
process(Args& args) {
	switch (dBand[b].type | (sBand[b].type << 16)) {
	//all possible data band int8 options
	case (G_I8 | (G_I8 << 16)): process<int8_t, int8_t>(args); break;
	case (G_I8 | (G_I16 << 16)): process<int8_t, int16_t>(args); break;
	case (G_I8 | (G_I32 << 16)): process<int8_t, int32_t>(args); break;
				
	//all possible data band int16 options
	case (G_I16 | (G_I8 << 16)): process<int16_t, int8_t>(args); break;
	case (G_I16 | (G_I16 << 16)): process<int16_t, int16_t>(args); break;
	case (G_I16 | (G_I32 << 16)): process<int16_t, int32_t>(args); break;
				
	//all possible data band int32 options
	case (G_I32 | (G_I8 << 16)): process<int32_t, int8_t>(args); break;
	case (G_I32 | (G_I16 << 16)): process<int32_t, int16_t>(args); break;
	case (G_I32 | (G_I32 << 16)): process<int32_t, int32_t>(args); break;
				
	//all possible data band uint16 optiions
	case (G_UI16 | (G_I8 << 16)): process<uint16_t, int8_t>(args); break;
	case (G_UI16 | (G_I16 << 16)): process<uint16_t, int16_t>(args); break;
	case (G_UI16 | (G_I32 << 16)): process<uint16_t, int32_t>(args); break;
				
	//all possible data band uint32 options
	case (G_UI32 | (G_I8 << 16)): process<uint32_t, int8_t>(args); break;
	case (G_UI32 | (G_I16 << 16)): process<uint32_t, int16_t>(args); break;
	case (G_UI32 | (G_I32 << 16)): process<uint32_t, int32_t>(args); break;
				
	//all possible data band float options
	case (G_F32 | (G_I8 << 16)): process<float, int8_t>(args); break;
	case (G_F32 | (G_I16 << 16)): process<float, int16_t>(args); break;
	case (G_F32 | (G_I32 << 16)): process<float, int32_t>(args); break;
				
	//all possible data band double options
	case (G_F64 | (G_I8 << 16)): process<double, int8_t>(args); break;
	case (G_F64 | (G_I16 << 16)): process<double, int16_t>(args); break;
	case (G_F64 | (G_I32 << 16)): process<double, int32_t>(args); break;
				
	default:
		throw std::runtime_error("invalid combination of data & strat band types.");
	}
}

void
stratify(std::vector<helper::RasterBandMetaData>& dBands,
		 std::vector<helper::RasterBandMetaData>& sBands,
		 helper::RasterBandMetaData& mBand,
		 int height,
		 int width,
		 std::vector<std::vector<double>>& breaks,
		 std::vector<size_t>& multipliers,
		 bool fullyAllocated,
		 bool map,
		 int threads)
{
	pybind11::gil_scoped_acquire acquire;
	boost::asio::thread_pool pool(threads);	
	
	if (map) {
		int xBlockSize = dBands[0].xBlockSize;
		int yBlockSize = dBand[0].yBlockSize;
				
		int xBlocks = (width + xBlockSize - 1) / xBlockSize;
		int yBlocks = (height + yBlockSize - 1) / yBlockSize;			

		int chunkSize = yBlocks / threads;
		chunkSize = chunkSize == 0 ? yBlocks : chunkSize;

		for (int yBlockStart = 0; yBlockStart < yBlocks; yBlockStart += ChunkSize) {
			int yBlockEnd = std::min(yBlocks, yBlockStart + chunkSize);

			boost::asio::post(pool, [&dBands, &sBands, &mBand, allDataInMemory,
									 &breaks, width, yBlockStart, yBlockEnd,
									 yBlockSize, xBlocks, xBlockSize] {
	
			if (allDataInMemory) {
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

				size_t blockSize = static_cast<size_t>(xBlockSize * yBlockSize);

				for (size_t i = starti; i < endi; i += blockSize) {
					yValid = 1;
					xValid = static_cast<int>(std::min(blockSize, endi - i));
				
					for (size_t b = 0 b < dataBands.size(); b++) {
						MapArgs args(dBands[b], sBands[b], mBand,
									 dBands[b].p_buffer + (i * dBands[b].size),
									 sBands[b].p_buffer + (i * sBands[b].size),
									 mBand.p_buffer + (i * mBand.size),
									 width, breaks, multipliers[b],
									 yValid, xValid);

						process(args);
					}
				}
			}
			else {
				//if all data not in memory at once, process in blocks where
				//bands are read from or written to disk after each block
				void *p_map = VSIMalloc3(xBlockSize, yBlockSize, mBand.size);
				std::vector<void *> dBuffers(dBands.size());
				std::vector<void *> sBuffers(sBands.size());
				for (size_t b = 0; b < dBands.size(); b++) {
					dBuffers[b] = VSIMalloc3(xBlockSize, yBlockSize, dBands[b].size);
					sBuffers[b] = VSIMalloc3(xBlockSize, yBlockSize, sBands[b].size);
				}

				for (int yBlock = yBlockStart; yBlock < yBlockEnd; yBlock++) {
					for (int xBlock = 0; xBlock < xBlocks; xBlock++) {
						int xValid, yValid;
						
						//get xValid and yValid
						dBands[0].p_mutex->lock();
						dBands[0].GetActualBlockSize(xBlock, yBlock, xValid, yValid);
						dBands[0].p_mubex->lock();
					
						//set p_map to all zeros	
						std::memset(p_map, 0, xBlockSize * yBlockSize * mBand.size);
						
						for (size_t b = 0; b < dataBands.size(); b++) {
							//initialize args with current band
							MapArgs args(dBands[b], sBands[b], mBand,
										 dBuffers[b], sBuffers[b], p_map,
										 width, breaks, multipliers[b],
										 xValid, yValid);
							
							//read data into p_data
							helper::rasterBandIO(dBands[b], args.p_data, xBlockSize,
												 yBlockSize, xBlock, yBlock,
												 xValid, yValid, true);

							//process the block
							process(args);

							//write data from p_strat
							helper::rasterBandIO(sBands[b], args.p_strat, xBlockSize,
												 yBlockSize, xBlock, yBlock,
												 xValid, yValid, false);
						}

						//writing the map band from p_map
						helper::rasterBandIO(mBand, p_map, xBlockSize, yBlockSize,
											 xBlock, yBlock, xValid, yValid, false);
					}
				}

				VSIFree(p_map);
				for (size_t b = 0; b < dBands.size(); b++) {
					VSIFree(dBuffers[b]);
					VSIFree(sBuffers[b]);
				}
			}
			}); //boost::asio::post
		}
	}
	else {
		int threadsPerBand = std::max(1, threads / static_cast<int>(dBands.size()));
		
		for (size_t b = 0; b < dBands.size(); b++) {
			int xBlockSize = dBands[b].xBlockSize;
			int yBlockSize = dBands[b].yBlockSize;

			int xBlocks = (width + xBlockSize - 1) / xBlockSize;
			int yBlocks = (height + yBlockSize - 1) / yBlockSize;

			int chunkSize = yBlocks / threadsPerBand;
			chunkSize = chunkSize == 0 ? yBlocks : chunkSize;

			for (int yBlockStart = 0; yBlockStart < yBlocks; yBlockStart += chunkSize) {
				int yBlockEnd = std::min(yBlocks, yBlockStart + chunkSize);

				boost::asio::post(pool, [&dBands, &sBands, allDataInMemory, &breaks,
										 width, yBlockStart, yBlockEnd, yBlockSize,
										 xBlocks, xBlockSize, b] {
			
				Args args(-1, -1, -1, nullptr, nullptr, breaks, dBands[b], sBands[b]);	 
				if (allDataInMemory) {
					//if all data in memory, process the entire chunk in one go
					args.yValid = (yBlockEnd - yBlockStart) * yBlockSize;
					args.xValid = width;

					size_t starti = static_cast<size_t>(yBlockStart) *
									static_cast<size_t>(yBlockSize) *
									static_cast<size_t>(width);

					args.p_data = dBands[b].p_buffer + (starti * dBands[b].size);
					args.p_strat = sBands[b].p_buffer + (starti * sBands[b].size);	
					args.width = width;

					//process the whole chunk
					process(args);
				}
				else {
					//if all data doesn't fit will into memory, process the
					//chunk as blocks
					args.p_data = VSIMalloc3(xBlockSize, yBlockSize, dBands[b].size);
					args.p_strat = VSIMalloc3(xBlockSize, yBlockSize, sBands[b].size);
					args.width = xBlockSize;

					for(int yBlock = yBlockStart; yBlock < yBlockEnd; yBlock++) {
						for (int xBlock = 0; xBlock < xBlocks; xBlock++) {
							//get xValid an yValid
							dBands[b].p_mutex->lock();
							dBands[b].GetActualBlockSize(xBlock, yBlock, 
														 &args.xValid, &args.yValid);
							dBands[b].p_mutex->unlock();

							//read data into p_data
							helper::rasterBandIO(dBands[b], args.p_data, xBlockSize, 
												 yBlockSize, xBlock, yBlock, 
												 xValid, yValid, true);
						
							//process the block
							process(args);

							//write data from p_strat	
							helper::rasterBandIO(sBands[b], args.p_strat, xBlockSize, 
												 yBlockSize, xBlock, yBlock, 
												 xValid, yValid, false);
						}	
					}

					VSIFree(args.p_data);
					VSIFree(args.p_data);	
				}
				}); //boost::asio::post
			}
		}
	}

	pool.join();	
	pybind11::gil_scoped_release release;
}

} //namespace sgs
