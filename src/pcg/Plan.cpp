#include "Plan.h"

// Plan pD with nbSectors beam angles and nbObj_s structures.
Plan::Plan(int pD, int nbSectors, int nbObj_s)
{
	planID = pD;
	nbItems = 0;
	itsSectorApertures.resize(nbSectors);
	its_obj_s.resize(nbObj_s);
	its_LB_s.resize(nbObj_s);
	its_LB_s2.resize(nbObj_s);
	itsTargetPhi = 99999999999999;
	isActive = 1;
}

// As above, with nbObj_o objectives.
Plan::Plan(int pD, int nbSectors, int nbObj_s, int nbObj_o)
{
	planID = pD;
	nbItems = 0;
	itsSectorApertures.resize(nbSectors);
	its_obj_s.resize(nbObj_s);
	its_LB_s.resize(nbObj_s);

	its_obj_o.resize(nbObj_o);
	its_LB_o.resize(nbObj_o);

	its_LB_s2.resize(nbObj_s);

	itsTargetPhi = 99999999999999;
	isActive = 1;
}

Plan::Plan(void)
{

}

Plan::~Plan(void)
{
}

void Plan::addItem(int itemID1, double itemWei)
{
	itemID.push_back(itemID1);
	itemWeight_o.push_back(itemWei);
	nbItems++;
}

// Copies the weight of each objective to the structures it contains (itemWeight)
// and extracts the weights of the active structures (itemWeight_struct_s).
void Plan::update_itsWeightsStruct_s_II(vector < int > itsActStructObj, vector <Object> & itsObjects)
{

	itemWeight.resize(its_obj_s.size(), 0);

	for (int objidx2 = 0; objidx2 < itsObjects.size(); objidx2++)
	{

		for (int objidx3 = 0; objidx3 < itsObjects[objidx2].get_itsStructures_size(); objidx3++)
		{
			int objidx = itsObjects[objidx2].get_itsStructures(objidx3);
			itemWeight[objidx] = itemWeight_o[objidx2];

		}
	}

	itemWeight_struct_s.resize(itsActStructObj.size());
	for (int objidx2 = 0; objidx2 < itemWeight_struct_s.size(); objidx2++)
	{
		int objidx = itsActStructObj[objidx2];
		itemWeight_struct_s[objidx2] = itemWeight[objidx];

	}
}

void Plan::remove_Facet( int facet)
{
	for (int i = 0; i < itsFacets_active.size(); i++)
	{
		if (facet == itsFacets_active[i]){
			itsFacets_active.erase(itsFacets_active.begin() + i);
			break;
		}
	}

	for (int i = 0; i < itsFacets_all.size(); i++)
	{
		if (facet == itsFacets_all[i]){
			itsFacets_all.erase(itsFacets_all.begin() + i);
			break;
		}
	}
}

void Plan::clear(int nbSectors)
{
	nbItems = 0;
	itsSectorApertures.clear();
	itsSectorApertures.resize(nbSectors);

	itsTargetPhi = 99999999999999;

	itsFacets_active.clear();
	itsFacets_all.clear();
}

// Prints the item weights (print_weights: objective, structure and active-structure weights).
void Plan::print()
{

	for (int k = 0; k < nbItems ; k++)
		std::cout << "itemID = " << itemID[k] << "   itemW = " << itemWeight[k] << "\t";
	std::cout << std::endl;

}

void Plan::print_weights()
{
	std::cout << "\n planId = " << planID << "\n";
	std::cout << "nbItems = " << nbItems << "\n";

	std::cout << "Object based = " << itemWeight_o.size() << "\n";

	for (int k = 0; k < itemWeight_o.size() ; k++)
		std::cout << "k = " << k << "\t itemWeight_o = " << itemWeight_o[k] << "\n";

	std::cout << "\n";

	std::cout << "Organ based = " << itemWeight.size() << "\n";

	for (int k = 0; k < itemWeight.size() ; k++)
		std::cout << "k = " << k << "\t itemWeight = " << itemWeight[k] << "\n";

	std::cout << "\n";

	std::cout << "non zero structure based = " << itemWeight_struct_s.size() << "\n";

	for (int k = 0; k < itemWeight_struct_s.size() ; k++)
		std::cout << "k = " << k << "\t itemWeight_struct_s = " << itemWeight_struct_s[k] << "\n";

}
