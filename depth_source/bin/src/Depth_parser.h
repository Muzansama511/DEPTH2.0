/*
This is part of DEPTH.
DEPTH (Version: 2.0) computes the closest distance of a residue/atom to bulk solvent and predicts small molecule binding site of a protein. 
Copyright (C) 2013, Kuan Pern Tan, Nguyen Thanh Binh, Raghavan Varadarajan and M.S. Madhusudhan

DEPTH is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
DEPTH is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public License along with DEPTH.  If not, see <http://www.gnu.org/licenses/>.
*/

# include <iostream>
# include <fstream>
# include <math.h>
# include <string>
# include <map>
# include <cmath>
# include "easystring.h"
using namespace std;

class residue_depth{ // class object to holder modeller accessibility information
	private:
	double _depth_all, _depth_MC, _depth_SC, _depth_SCP, _depth_SCNP;
	string _restype, _resSeq;

	public:
	residue_depth(){}
	~residue_depth(){}

	// set and get functions
	void set_resSeq(string s){
		_resSeq = s;
	} // end set_resSeq
	void set_restype(string s){
		_restype = s;
	} // end set_restype
	void set_depth_all(double s){
		_depth_all = s;
	} // end set_		
	void set_depth_SCNP(double s){
		_depth_SCNP = s;
	} // end set_		
	void set_depth_SCP(double s){
		_depth_SCP = s;
	} // end set_		
	void set_depth_SC(double s){
		_depth_SC = s;
	} // end set_		
	void set_depth_MC(double s){
		_depth_MC = s;
	} // end set_

	double depth_all(){
		return _depth_all;
	} // end 
	double depth_SCNP(){
		return _depth_SCNP;
	} // end 
	double depth_SCP(){
		return _depth_SCP;
	} // end 
	double depth_SC(){
		return _depth_SC;
	} // end 
	double depth_MC(){
		return _depth_MC;
	} // end 
	string restype(){
		return _restype;
	} // end restype
	string resSeq(){
		return _resSeq;
	} // end resSeq

}; // end class


class Depth{
	private:
	vector <residue_depth> data;
	vector <string> bufferline, _all_residues;
	string line, resSeq, restype;
	long d;
	map <string, long> finder;

	public:
	Depth(string fname){
		d = -1;
		ifstream fdepth; fdepth.open(fname.c_str());
		while (!fdepth.eof()){
			getline(fdepth, line);
			if (line.size() == 0){
				continue;
			} // end if
			if (line.substr(0, 1) == "#"){
				continue;
			} // end if
	
			// read data
			bufferline = split(line, "\t");
			resSeq = bufferline[0];
			restype = bufferline[1];

			data.push_back(residue_depth());
			d = d + 1;
			finder[resSeq] = d;
			_all_residues.push_back(resSeq);

			if (isNumeric(bufferline[2])){
				data[d].set_depth_all(atof(bufferline[2].c_str()));
			} else {
				data[d].set_depth_all(-99);
			} // end if

			if (isNumeric(bufferline[4])){
				data[d].set_depth_MC(atof(bufferline[4].c_str()));
			} else {
				data[d].set_depth_MC(-99);
			} // end if

			if (isNumeric(bufferline[6])){
				data[d].set_depth_SC(atof(bufferline[6].c_str()));
			} else {
				data[d].set_depth_SC(-99);
			} // end if

			if (isNumeric(bufferline[8])){
				data[d].set_depth_SCP(atof(bufferline[8].c_str()));
			} else {
				data[d].set_depth_SCP(-99);
			} // end if

			if (isNumeric(bufferline[10])){
				data[d].set_depth_SCNP(atof(bufferline[10].c_str()));
			} else {
				data[d].set_depth_SCNP(-99);
			} // end if
		} // end while
		fdepth.close(); fdepth.clear();
	} // end Depth
	~Depth(){}

	residue_depth residue(string resSeq){
		return data[finder[resSeq]];
	} // end residue_depth

	residue_depth residue(long k){
		return data[k];
	} // end residue_depth

	vector <string> all_residues(){
		return _all_residues;
	} // end all_residues

}; // end class


