// One objective of the bi-objective problem: the list of structures
// (tissue indices) whose penalties are summed into this objective, and their
// total number of voxels. Objectives are defined in the case configuration file
// (the objective column of each structure; 0 = not in any objective).

#ifndef OBJECT_H
#define OBJECT_H

#include <iostream>			/* Need for printf */
#include <vector>			/* Need for vector */
using std::vector;

class Object
{
public:

	//constructor
	Object(void);
	~Object(void);

	//Set methods
	void 			add_structure(int v) {itsStructures.push_back(v);}
	void 			add_its_nb_voxels(int v) {its_nb_voxels += v;}


	//Get methods
	vector < int >	get_itsStructures(){return itsStructures;}
	int 			get_itsStructures(int i){return itsStructures[i];}
	int 			get_itsStructures_size () {return itsStructures.size();}

	int 			get_its_nb_voxels() {return its_nb_voxels;}

private:

	vector < int > itsStructures;	// tissue indices belonging to this objective
	int 			its_nb_voxels;	// total voxels of these tissues

};

#endif
