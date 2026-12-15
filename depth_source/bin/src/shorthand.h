/*
This is part of DEPTH.
DEPTH (Version: 2.0) computes the closest distance of a residue/atom to bulk solvent and predicts small molecule binding site of a protein. 
Copyright (C) 2013, Kuan Pern Tan, Nguyen Thanh Binh, Raghavan Varadarajan and M.S. Madhusudhan

DEPTH is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
DEPTH is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public License along with DEPTH.  If not, see <http://www.gnu.org/licenses/>.
*/

# ifndef SHORTHAND_H
# define SHORTHAND_H

# include <cstdlib>
# include <iostream>
# include <string>
# include <vector>
# include <map>
# include <set>
# include <algorithm>
# include <fstream>
# include <sstream>
# include <stdio.h>
# include <math.h>
# include "easystring.h"

using namespace std;

double array_max(unsigned long size, double x[]){ // find maximum number from an array
	double output = x[0];
	for (unsigned long i = 0; i < size; ++i){
		output = max(output, x[i]);
	} // end for
	return output;
} // end array_max

double array_min(unsigned long size, double x[]){ // find minimum number from an array
	double output = x[0];
	for (unsigned long i = 0; i < size; ++i){
		output = min(output, x[i]);
	} // end for
	return output;
} // end array_max

unsigned long line_count(string filename){ // count non-blank line of a file
	unsigned long output = 0;
	string line;
	ifstream fin; fin.open(filename.c_str());
	while (! fin.eof()){
		getline(fin, line);
		if (line.size() == 0){
			continue;
		} // end if
		output = output + 1;
	} // end while
	fin.close(); fin.clear();
	return output;
} // end line_count

double line(double x1, double y1, double x2, double y2, double x){
	return y2 - ((y2-y1) / (x2-x1)) * (x2-x);
} // end line


double round_double(double x, long dec){
	if (dec <= 0){
		return double(long(x));
	} else {
		long w = long(x);
		long p = 10;
		for (long i = 1; i < dec; ++i){
			p = p*10;
		} // end for
		double decimal = p*(x - w);
		double decimal_new;
		if ( decimal - long(decimal) > 0.5){
			decimal_new = long(decimal + 1);
		} else {
			decimal_new = long(decimal);
		} // end if
		decimal_new = decimal_new/p;
		return w + decimal_new;
	} // end if
} // end round_double

vector <long> set2vec(set <long> S){
	vector <long> output;
	for (set <long>::iterator iter = S.begin(); iter != S.end(); ++iter){
		output.push_back(*iter);
	} // end for
	return output;
} // end set2vec

vector <string> set2vec (set <string> s){
	vector <string> output;
	for (set <string>::iterator iter = s.begin(); iter != s.end(); ++iter){
		output.push_back(*iter);
	} // end for
	return output;
} // end set2vec

vector <pair <string, string> > set2vec(set <pair <string, string> > s){
	vector <pair <string, string> > output;
	for (set <pair <string, string> >::iterator iter = s.begin(); iter != s.end(); ++iter){
		output.push_back(*iter);
	} // end for
	return output;
} // end set2vec

set <long> vec2set(vector <long> input){
	set <long> non_redun_list;
	for (unsigned long i = 0; i < input.size(); ++i){
		non_redun_list.insert(input[i]);
	} // end for
	return non_redun_list;
} // end set2vec



vector <long> non_redundant(vector <long> input){
	sort(input.begin(), input.end());
	vector<long>::iterator it;

	// using default comparison:
	it = unique(input.begin(), input.end());
	input.resize(it - input.begin() );

	return input;
} // end for

vector <string> non_redundant(vector <string> input){
	sort(input.begin(), input.end());
	vector<string>::iterator it;

	// using default comparison:
	it = unique(input.begin(), input.end());
	input.resize(it - input.begin() );

	return input;
} // end for


bool is_element(long i, set <long> box){
	if (box.find(i) != box.end()){
		return 1;
	} else {
		return 0;
	} // end if
} // end is_element


bool is_element(long p, vector <long> box){
	for (unsigned long i = 0; i < box.size(); ++i){
		if (box[i] == p){
			return 1;
		} // end if
	} // end for
	return 0;
} // end is_element

bool is_element(string p, vector <string> box){
	for (unsigned long i = 0; i < box.size(); ++i){
		if (box[i] == p){
			return 1;
		} // end if
	} // end for
	return 0;
} // end is_element

bool is_element(double i, set <double> box){
	if (box.find(i) != box.end()){
		return 1;
	} else {
		return 0;
	} // end if
} // end is_element

// round to nearest integer
long near_round(double s){
	double dec = s - long(s);
	if (dec >= 0.5){
		return long(s) + 1;
	} else {
		return long(s);
	} // end if
} // end near_round

// decimal round
double dec_round(double s, long dec){
	double up = 10;
	for (long i = 0; i < dec - 1; ++i){
		up = up*10;
	} // end for
	long m = near_round(s*up);
	return m / up;
} // end dec_round

// pseudo-pdb writer
string pdb_line(string atom, long serial, string name, string altLoc, string resName, string chainID, string resSeq, string iCode, double x, double y, double z, double occupancy, double T, string element = "", string charge = ""){
	string line = "";
	line = align(atom,6,"l") + align(num2string(serial),5,"r") + "  " + align(name,3,"l") + align(altLoc,1,"l") + align(resName,3,"l") + " " + align(chainID,1,"l") + align(resSeq,4,"r") + align(iCode,1,"l") + "   " + align(strf(dec_round(x,3),3,0),8,"r") + align(strf(dec_round(y,3),3,0),8,"r") + align(strf(dec_round(z,3),3,0),8,"r") + align(strf(dec_round(occupancy,2),2,0),6,"r") + align(strf(dec_round(T,2),2,0),6,"r") + "          " + align(element,2,"l") + align(charge,2,"r") + "\n";
	return line;
} // end pdb_line

string cif_line(string group_PDB , long id , string type_symbol , string label_atom_id , string label_alt_id, string  label_comp_id , string label_asym_id , long label_entity_id , long label_seq_id, string  pdbx_PDB_ins_code , double Cartn_x , double Cartn_y , double Cartn_z, double  occupancy, double  B_iso_or_equiv, long  pdbx_formal_charge , long auth_seq_id , string auth_comp_id , string auth_asym_id , string auth_atom_id, long pdbx_PDB_model_num){
	string line = "";
	line = group_PDB + " " + num2string(id) + " " + type_symbol + " " + label_atom_id + " " + label_alt_id+ " " +  label_comp_id + " " + label_asym_id + " " + num2string(label_entity_id) + " " + num2string(label_seq_id)+ " " +  pdbx_PDB_ins_code + " " + strf(dec_round(Cartn_x,3),3,0) + " " + strf(dec_round(Cartn_y,3),3,0) + " " + strf(dec_round(Cartn_z,3),3,0)+ " " +  strf(dec_round(occupancy,2),2,0)+ " " +  strf(dec_round(B_iso_or_equiv,2),2,0)+ " " +  num2string(pdbx_formal_charge) + " " + num2string(auth_seq_id) + " " + auth_comp_id + " " + auth_asym_id + " " + auth_atom_id + " " +  num2string(pdbx_PDB_model_num) + "\n";
	return line;
} // end pdb_line

double dist(double x1, double y1, double z1, double x2, double y2, double z2){
	double dx, dy, dz;
	dx = (x1-x2); dy = (y1-y2); dz = (z1-z2);
	return sqrt(dx*dx + dy*dy + dz*dz);
} // end dist

set <long> set_substract(set <long> A, set <long> B){
	vector <long> pre_output;
	vector <long> adapt_B = set2vec(B);
	for ( set <long> ::iterator iter = A.begin(); iter != A.end(); ++iter){
		if (!(is_element(*iter, adapt_B))){
			pre_output.push_back(*iter);
		} // end if
	} // end for
	return vec2set(pre_output);
} // end set_substract

bool between(double x, double low, double high){
	if ( (low <= x) && (x <= high) ) {
		return 1;
	} else {
		return 0;
	} // end if
} // end between 

# endif
