// A pair (int v, double weight). Used as (voxel index, dose) in
// Tissue::itsVoxelsActDose and as (neighbour, distance) in Pareto_MOCG.

#ifndef ADJLIST_H
#define ADJLIST_H

#include <vector>
using std::vector;

class AdjList
{
public:

	// Constructive methods
	AdjList(int _v, double _w);
	AdjList(int _v);
	AdjList();
	~AdjList(void);

	// GET  methods
    int 	getV()  { return v; }
    double 	getWeight()  { return weight; }

	// SET methods
	void set_weight(double _w) { weight = _w; }
	void set_v(int _v){ v = _v;}

	bool operator < (const AdjList& str) const { return (weight < str.weight); }	// order by weight

private:
    int 	v;
    double 	weight;
};

#endif
