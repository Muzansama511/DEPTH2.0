/*
This is part of DEPTH.
DEPTH (Version: 2.0) computes the closest distance of a residue/atom to bulk solvent and predicts small molecule binding site of a protein. 
Copyright (C) 2013, Kuan Pern Tan, Nguyen Thanh Binh, Raghavan Varadarajan and M.S. Madhusudhan

DEPTH is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
DEPTH is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public License along with DEPTH.  If not, see <http://www.gnu.org/licenses/>.
*/

// c++ version of distance matrix script
// Author: Tan Kuan Pern

# include <iostream>
# include <string>
# include <map>
# include <math.h>
# include <fstream>
# include "PDB.h"
using namespace std;

std::vector <long> build_neighbour_valid(long i, long x_box, long y_box, long box_no){
	vector <long> output;
	long xy_box = x_box*y_box;
	long neighbour_buffer[27] = {i, i+1, i+x_box-1, i+x_box, i+x_box+1, i-1, i-x_box-1, i-x_box, i-x_box+1, i-xy_box-x_box-1, i-xy_box-x_box, i-xy_box-x_box+1, i-xy_box-1, i-xy_box, i-xy_box+1, i-xy_box+x_box-1, i-xy_box+x_box, i-xy_box+x_box+1, i+xy_box-x_box-1, i+xy_box-x_box, i+xy_box-x_box+1, i+xy_box-1, i+xy_box, i+xy_box+1, i+xy_box+x_box-1, i+xy_box+x_box, i+xy_box+x_box+1};
	for (long j = 0; j < 27; ++j){
		if (neighbour_buffer[j] >= 0){
			if (neighbour_buffer[j] < box_no+1){
				output.push_back(neighbour_buffer[j]);
			} // end if
		} // end if
	} // end for
	return output;
} // end neighbour


class self_distmatrix{
	private:

	public:
	self_distmatrix(){}
	~self_distmatrix(){}

	void compute(string input_fname1, double cut_off, string output_fname){
		// read pdb file	
		vector <string> keywords;
		keywords.push_back("ATOM"); keywords.push_back("HETATM");
		PDB pdb = PDB(input_fname1, keywords);

		// declare output file
		ofstream outfile;
		outfile.open(output_fname.c_str());

		// parameters for boxes
		long x_box, y_box, z_box, box_no;

		// max and min of each dimension
		double max_x = pdb.x(0); double max_y = pdb.y(0); double max_z = pdb.z(0);
		double min_x = pdb.x(0); double min_y = pdb.y(0); double min_z = pdb.z(0);

		for (unsigned long i = 0; i < pdb.size(); i++){
			// x dimension
			if (pdb.x(i) > max_x){
				max_x = pdb.x(i);
			} else if (pdb.x(i) < min_x){
				min_x = pdb.x(i);
			} // end if
			if (pdb.y(i) > max_y){
				max_y = pdb.y(i);
			} else if (pdb.y(i) < min_y){
				min_y = pdb.y(i);
			} // end if
			if (pdb.z(i) > max_z){
				max_z = pdb.z(i);
			} else if (pdb.z(i) < min_z){
				min_z = pdb.z(i);
			} // end if
		} // end for

		x_box = long((max_x - min_x)/cut_off) + 1;
		y_box = long((max_y - min_y)/cut_off) + 1;
		z_box = long((max_z - min_z)/cut_off) + 1;
		box_no = x_box*y_box*z_box;

		vector <long> box_content[box_no+1];
		// compute cell membership
		long x_index, y_index, z_index, cell_index;
		for (unsigned long i = 0; i < pdb.size(); i++){
			x_index = long((pdb.x(i) - min_x) / cut_off) + 1;
			y_index = long((pdb.y(i) - min_y) / cut_off) + 1;
			z_index = long((pdb.z(i) - min_z) / cut_off) + 1;
			cell_index = x_index + (y_index-1)*(x_box) + (z_index-1)*(x_box*y_box);
			box_content[cell_index].push_back(i);
		} // end for

		// declare neighbourhoods
		vector <long> neighbour[box_no+1];
		for (long i = 0; i < box_no+1; i++){
			neighbour[i] = build_neighbour_valid(i, x_box, y_box, box_no);
		} // end for

		// compute inter-distances within cell
		string compare1, compare2;
		double x1, y1, z1, x2, y2, z2, distance;
		string resName1 = ""; string resName2 = "";

		// compute inter-distances between cells
		for (long i = 1; i < box_no + 1; i++) { // for every box
			for (unsigned long n = 0; n < neighbour[i].size(); n++){ // select its neighbour
				if (neighbour[i][n] < box_no + 1 ) {
					for (unsigned long atom1 = 0; atom1 < box_content[i].size(); atom1++) {	//every atom from box
						for (unsigned long atom2 = 0; atom2 < box_content[neighbour[i][n]].size(); atom2++){ // to atom from neighbour box
							if (1){
								x1 = pdb.x(box_content[i][atom1]);
								y1 = pdb.y(box_content[i][atom1]);
								z1 = pdb.z(box_content[i][atom1]);
								x2 = pdb.x(box_content[neighbour[i][n]][atom2]);
								y2 = pdb.y(box_content[neighbour[i][n]][atom2]);
								z2 = pdb.z(box_content[neighbour[i][n]][atom2]);
								distance = dist(x1,y1,z1,x2,y2,z2);

								// write output
								if (distance <= cut_off){
									resName1 = pdb.resName(box_content[i][atom1]);
									resName2 = pdb.resName(box_content[neighbour[i][n]][atom2]);
	
									compare1 = pdb.chainID(box_content[i][atom1])+":"+pdb.resSeq(box_content[i][atom1]);
									compare2 = pdb.chainID(box_content[neighbour[i][n]][atom2])+":"+pdb.resSeq(box_content[neighbour[i][n]][atom2]);
	
									if (compare1 <= compare2) {
										outfile << compare1 << ' ' << compare2 << ' ' << resName1 << ' ' << resName2 << " ( " << pdb.serial(box_content[i][atom1]) << " , "  << pdb.serial(box_content[neighbour[i][n]][atom2]) << " ) : " << distance << endl;
									} else if (compare1 > compare2) {
										outfile << compare2 << ' ' << compare1 << ' ' << resName2 << ' ' << resName1 << " ( " << pdb.serial(box_content[neighbour[i][n]][atom2]) << " , "  << pdb.serial(box_content[i][atom1]) << " ) : " << distance << endl;
									} // end if
								} // end if
							} // end if
						} // end for
					} // end for
				} // end if
			} // end for
		} // end for		
		outfile.close();
	} // end compute
}; // end class
