/*
This is part of DEPTH.
DEPTH (Version: 2.0) computes the closest distance of a residue/atom to bulk solvent and predicts small molecule binding site of a protein. 
Copyright (C) 2013, Kuan Pern Tan, Nguyen Thanh Binh, Raghavan Varadarajan and M.S. Madhusudhan

DEPTH is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
DEPTH is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public License along with DEPTH.  If not, see <http://www.gnu.org/licenses/>.
*/

# ifndef PDB_H
# define PDB_H

# include <string>
# include <vector>
# include "easystring.h"
# include "shorthand.h"
# include <cstdlib>
# include <set>
# include <fstream>
# include <sstream>
# include <stdio.h>
# include <iostream>
using namespace std;


class PDB{
	private:
	vector <string> _atom, _name, _altLoc, _resName, _chainID, _resSeq, _iCode, _element, _charge;
	set < pair <string, string> > _residue_list;
	vector <double> _x, _y, _z, _occupancy, _T;
	vector <long> _serial;
	map < pair <string, string>, vector <long> > _residue;

	public:
	PDB(string filename, bool read_hetero, bool read_modified){
		string residue_20 [20] = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLU", "GLN", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"};
		vector <string> normal_residues(&residue_20[0], &residue_20[19]);
		string line, __atom, __element, __iCode, __altLoc, __resName;
		bool read = 0;
		long missed_n;
		string spaces = "                              ";

		ifstream fpdb; fpdb.open(filename.c_str());
		while (!fpdb.eof()){
			getline(fpdb, line);
			if (line.size() >= 54){ // at least contains coordinates
				if (line.size() < 80){
					line = line + spaces;
				} // end if
				try{
					__atom = strip(line.substr(0,6-0));
					if (__atom == "ATOM"){
						read = 1;
					} else if (__atom == "HETATM"){
						if (read_hetero == 1){
							read = 1;
						} else {
							read = 0;
						} // end if
					} else {
							read = 0;
					} // end if
					if (read == 1) {
						__element = strip(line.substr(76, 78-76));
						if (__element != "H") {
							__iCode = strip(line.substr(26, 27-26));
							if (__iCode == "") {
								__altLoc = line.substr(16, 17-16);
								if ( ( __altLoc == " ") || (__altLoc == "A") || (__altLoc == "1") ) {
									__resName = strip(line.substr(17, 20-17));
									read = 0;
									if (is_element(__resName, normal_residues)){
										read = 1;
									} else {
										if (read_modified == 1){
											read = 1;
										} // end if
									} // end if
									if (read == 1){
										_atom.push_back(strip(__atom));
										_serial.push_back(long(atof(line.substr(6, 11-6).c_str())));
										_name.push_back(line.substr(12, 16-12));
										_altLoc.push_back(strip(__altLoc));
										_resName.push_back(strip(__resName));
										_chainID.push_back(strip(line.substr(21, 22-21)));
										_resSeq.push_back(strip(line.substr(22, 26-22)));
										_iCode.push_back(strip(line.substr(26, 27-26)));
										_x.push_back(atof(line.substr(30, 38-30).c_str()));
										_y.push_back(atof(line.substr(38, 46-38).c_str()));
										_z.push_back(atof(line.substr(46, 54-46).c_str()));
										_occupancy.push_back(atof((line.substr(54, 60-54).c_str())));
										_T.push_back(atof(line.substr(60, 66-60).c_str()));
										__element = strip(line.substr(76, 78-76));
										_charge.push_back(strip(line.substr(78, 80-78)));
									} // end if
								} // end if
							} // end if
						} // end if
					} // end if
				} catch (exception& out_of_range){
					// do nothing
				} // end try
			} // end if
		} // end while
		fpdb.close(); fpdb.clear();

		// fill in void for possible missing values
		missed_n = _x.size() - _occupancy.size();
		for (long i = 0; i < missed_n; ++i){
			_occupancy.push_back(0);
		} // end for
		missed_n = _x.size() - _T.size();
		for (long i = 0; i < missed_n; ++i){
			_T.push_back(0);
		} // end for
		missed_n = _x.size() - _element.size();
		for (long i = 0; i < missed_n; ++i){
			_element.push_back("");
		} // end for
		missed_n = _x.size() - _charge.size();
		for (long i = 0; i < missed_n; ++i){
			_charge.push_back(string(""));
		} // end for
	} // end PDB

	PDB(string filename, vector <string> keywords){ // overload
		string line, __atom, __element, __iCode, __altLoc, __resName;
		long missed_n;
		string spaces = "                              ";

		ifstream fpdb; fpdb.open(filename.c_str());
		while (!fpdb.eof()){
			getline(fpdb, line);
			if (line.size() >= 54){ // at least contains coordinates
				if (line.size() < 80){
					line = line + spaces;
				} // end if
				try{
					__atom = strip(line.substr(0,6-0));
					if (is_element(__atom, keywords)){
						_atom.push_back(strip(__atom));
						_serial.push_back(long(atof(line.substr(6, 11-6).c_str())));
						_name.push_back(strip(line.substr(13, 16-13)));
						_altLoc.push_back(line.substr(16, 17-16));
						_resName.push_back(strip(line.substr(17, 20-17)));
						_chainID.push_back(strip(line.substr(21, 22-21)));
						_resSeq.push_back(strip(line.substr(22, 26-22)));
						_iCode.push_back(strip(line.substr(26, 27-26)));
						_x.push_back(atof(line.substr(30, 38-30).c_str()));
						_y.push_back(atof(line.substr(38, 46-38).c_str()));
						_z.push_back(atof(line.substr(46, 54-46).c_str()));
						_occupancy.push_back(atof((line.substr(54, 60-54).c_str())));
						_T.push_back(atof(line.substr(60, 66-60).c_str()));
						_element.push_back(strip(line.substr(76, 78-76)));
						_charge.push_back(strip(line.substr(78, 80-78)));
						_residue_list.insert( make_pair(strip(line.substr(21, 22-21)), strip(line.substr(22, 26-22))));
					} // end if
				} catch (exception& out_of_range){
					// do nothing
				} // end try
			} // end if
		} // end while
		fpdb.close(); fpdb.clear();

		// fill in void for possible missing values
		missed_n = _x.size() - _occupancy.size();
		for (long i = 0; i < missed_n; ++i){
			_occupancy.push_back(0);
		} // end for
		missed_n = _x.size() - _T.size();
		for (long i = 0; i < missed_n; ++i){
			_T.push_back(0);
		} // end for
		missed_n = _x.size() - _element.size();
		for (long i = 0; i < missed_n; ++i){
			_element.push_back("");
		} // end for
		missed_n = _x.size() - _charge.size();
		for (long i = 0; i < missed_n; ++i){
			_charge.push_back(string(""));
		} // end for

		// group atom into residue
		for (unsigned long i = 0; i < _x.size(); ++i){
			_residue[make_pair(_chainID[i], _resSeq[i])].push_back(i);
		} // end for

	} // end PDB

	~PDB(){}

	// size
	unsigned long size(){
		return _x.size();
	} // end size

	// set and get functions
	vector <string> atom(){
		return _atom;
	} // end atom()
	string atom(long i){
		return _atom[i];
	} // end atom()
	void set_atom(long i, string s){
		_atom[i] = s;
	} // end set

	vector <long> residue(pair <string, string> resname){
		return _residue[resname];
	} // end reside

	set < pair <string, string> > residue_list(){
		return _residue_list;
	} // end residue_list

	vector <string> name(){
		return _name;
	} // end atom()
	string name(long i){
		return _name[i];
	} // end atom()
	void set_name(long i, string s){
		_name[i] = s;
	} // end set

	vector <string> altLoc(){
		return _altLoc;
	} // end atom()
	string altLoc(long i){
		return _altLoc[i];
	} // end atom()
	void set_altLoc(long i, string s){
		_altLoc[i] = s;
	} // end set

	vector <string> resName(){
		return _resName;
	} // end atom()
	string resName(long i){
		return _resName[i];
	} // end atom()
	void set_resName(long i, string s){
		_resName[i] = s;
	} // end set

	vector <string> chainID(){
		return _chainID;
	} // end atom()
	string chainID(long i){
		return _chainID[i];
	} // end atom()
	void set_chainID(long i, string s){
		_chainID[i] = s;
	} // end set

	vector <string> resSeq(){
		return _resSeq;
	} // end atom()
	string resSeq(long i){
		return _resSeq[i];
	} // end atom()
	void set_resSeq(long i, string s){
		_resSeq[i] = s;
	} // end set

	vector <string> iCode(){
		return _iCode;
	} // end atom()
	string iCode(long i){
		return _iCode[i];
	} // end atom()
	void set_iCode(long i, string s){
		_iCode[i] = s;
	} // end set

	vector <string> element(){
		return _element;
	} // end atom()
	string element(long i){
		return _element[i];
	} // end atom()
	void set_element(long i, string s){
		_element[i] = s;
	} // end set

	vector <string> charge(){
		return _charge;
	} // end atom()
	string charge(long i){
		return _charge[i];
	} // end atom()
	void set_charge(long i, string s){
		_charge[i] = s;
	} // end set

	vector <double> x(){
            return _x;
	} // end atom()
	double x(long i){
		return _x[i];
	} // end atom()
	void set_x(long i, double s){
		_x[i] = s;
	} // end set

	vector <double> y(){
            return _y;
	} // end atom()
	double y(long i){
		return _y[i];
	} // end atom()
	void set_y(long i, double s){
		_y[i] = s;
	} // end set

	vector <double> z(){
            return _z;
	} // end atom()
	double z(long i){
		return _z[i];
	} // end atom()
	void set_z(long i, double s){
		_z[i] = s;
	} // end set

	vector <double> T(){
            return _T;
	} // end atom()
	double T(long i){
		return _T[i];
	} // end atom()
	void set_T(long i, double s){
		_T[i] = s;
	} // end set

	vector <double> occupancy(){
            return _occupancy;
	} // end atom()
	double occupancy(long i){
		return _occupancy[i];
	} // end atom()
	void set_occupancy(long i, double s){
		_occupancy[i] = s;
	} // end set

	vector <long> serial(){
            return _serial;
	} // end atom()
	double serial(long i){
		return _serial[i];
	} // end atom()
	void set_serial(long i, long s){
		_serial[i] = s;
	} // end set

	// write to file
	void write(string outfilename){
		ofstream fout; fout.open(outfilename.c_str());
		for (unsigned long i = 0; i < _x.size(); ++i){
			fout << pdb_line(_atom[i], _serial[i], _name[i], _altLoc[i], _resName[i], _chainID[i], _resSeq[i], _iCode[i], _x[i], _y[i], _z[i], _occupancy[i], _T[i], _element[i], _charge[i]);
		} // end for
		fout.close(); fout.clear();
	} // end write
}; // end class

# endif
