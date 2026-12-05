#ifndef GLIBCRAND_H
#define GLIBCRAND_H

// Portable re-implementation of glibc's srand()/rand() (the default TYPE_3
// additive-feedback generator). The original experiments ran on Linux
// (Compute Canada, glibc) and drew the random voxel sample with
// srand(1); rand(). The C library rand() differs between platforms (e.g.
// macOS), so this class reproduces the glibc sequence exactly on any system.

#include <cstdint>

class GlibcRand
{
public:
	// seed as srand(seed); seed 0 is treated as 1, like glibc
	explicit GlibcRand(unsigned int seed = 1) { seedWith(seed); }

	void seedWith(unsigned int seed)
	{
		if (seed == 0) seed = 1;
		int32_t r[34];
		r[0] = int32_t(seed);
		for (int i = 1; i < 31; i++) {
			// r[i] = (16807 * r[i-1]) % 2147483647, computed without overflow (Schrage)
			const int32_t hi = r[i - 1] / 127773, lo = r[i - 1] % 127773;
			int32_t word = 16807 * lo - 2836 * hi;
			if (word < 0) word += 2147483647;
			r[i] = word;
		}
		for (int i = 31; i < 34; i++) r[i] = r[i - 31];
		for (int i = 0; i < 34; i++) state[i] = uint32_t(r[i]);
		idx = 34;
		for (int i = 34; i < 344; i++) next();   // discard the first 310 outputs
	}

	// Same values as glibc rand(): uniform in [0, RAND_MAX] with RAND_MAX = 2147483647.
	int operator()() { return int(next() >> 1); }

	static const int max_value = 2147483647;

private:
	uint32_t next()
	{
		// o[i] = o[i-31] + o[i-3] (mod 2^32), kept in a circular buffer of 34
		const uint32_t v = state[(idx - 31) % 34] + state[(idx - 3) % 34];
		state[idx % 34] = v;
		idx++;
		return v;
	}

	uint32_t state[34];
	unsigned long idx;
};

#endif
