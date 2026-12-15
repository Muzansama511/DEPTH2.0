/*
This is part of DEPTH.
DEPTH (Version: 2.0) computes the closest distance of a residue/atom to bulk solvent and predicts small molecule binding site of a protein. 
Copyright (C) 2013, Kuan Pern Tan, Nguyen Thanh Binh, Raghavan Varadarajan and M.S. Madhusudhan

DEPTH is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
DEPTH is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public License along with DEPTH.  If not, see <http://www.gnu.org/licenses/>.
*/

# include <iostream>
# include <string>
# include <fstream>
# include <map>
# include <stdlib.h>
# include "easystring.h"
# include "shorthand.h"
# include "PDB.h"
# include "CIF.h"
using namespace std;

class depth_recorder{
	private:
	vector <double> recorder;
	double mean, stdev;
	string name, restype;

	public:
	depth_recorder(){} // end depth_recorder
	~depth_recorder(){}

	void set_name(string _name){
		name = _name;
	} // end set_name

	void insert(double d){
		recorder.push_back(d);
	} // end insert

	void consolidate(){
		mean = 0; stdev = 0;
		for (unsigned long i = 0; i < recorder.size(); ++i){
			mean = mean + recorder[i]; stdev = stdev + recorder[i]*recorder[i];
		} // end for
		if (recorder.size() != 0){
			mean = mean / recorder.size();
			stdev = sqrt(stdev / recorder.size() - mean*mean);
		} else {
			mean = -99; stdev = -99;
		} // end if
	} // end consolidate
	
	void set_restype(string _restype_in){
		restype = _restype_in;
	} // end set_restype

	string res_type(){
		return restype;
	}// end res_type

	double get_mean(){
		return mean;
	} // end get_mean

	double get_stdev(){
		return stdev;
	} // end get_stdev

	string get_name(){
		return name;
	} // end get_name
}; // end class

string check_value(double s){
	if (s != -99){
		return align(strf(num2string(s),2,0), 6, "r");
	} else {
		return align("nan", 6, "r");
	} // end if
} // end check_value


class depth_assigner{ // Usage: consolidate atomic depth into residue depth
	private:
	string bufferline, resSeq, name, resname, restype, chain_i, seq_i;
	char element;
	vector <string> seq, residue_list, keywords;
	vector <long> atoms;
	map <string, depth_recorder> res_record, mc_record, sc_record, sc_polar_record, sc_nonpolar_record;

	public:
	depth_assigner(){
		keywords.push_back("ATOM");
	};
	~depth_assigner(){};

	map <string, double> assign(string input_pdb, string output_fname){
		PDB mdl = PDB(input_pdb, keywords);
		for (unsigned long i = 0; i < mdl.size(); ++i){
			resname = mdl.chainID(i)+":"+mdl.resSeq(i);
			if ((is_element(resname, residue_list) == 0)&& split(resname, ":").size() == 2){
				residue_list.push_back(resname);
			} // end if
		} // end for

		for (unsigned long i = 0; i < residue_list.size(); ++i){
			// cout<< i << " " << residue_list.size() <<endl;
			resname = residue_list[i];
			// cout<<"resname "<< resname <<endl;
			chain_i = split(residue_list[i], ":")[0];
			// cout<<"chain_i "<< chain_i << endl;

			seq_i = split(residue_list[i], ":")[1];
			// cout<<"seq_i "<< seq_i <<endl;

			atoms = mdl.residue(make_pair(chain_i, seq_i));
			// cout<<"atoms "<< atoms.size() <<endl;

			restype = mdl.resName(atoms[0]);
			// cout<<"restype "<< restype<<endl;

			// cout << "resname: " << resname << " restype: " << restype << " atoms: " << atoms.size() << " chain: " << chain_i << " seq: " << seq_i << endl;

			// begin updating //
			res_record.insert(make_pair(resname, depth_recorder()));
			res_record[resname].set_restype(restype);

			mc_record.insert(make_pair(resname, depth_recorder()));
			mc_record[resname].set_restype(restype);

			sc_record.insert(make_pair(resname, depth_recorder()));
			sc_record[resname].set_restype(restype);

			sc_polar_record.insert(make_pair(resname, depth_recorder()));
			sc_polar_record[resname].set_restype(restype);

			sc_nonpolar_record.insert(make_pair(resname, depth_recorder()));
			sc_nonpolar_record[resname].set_restype(restype);
			// cout << "Done with assignments problem is in for loop"<<endl;
			for (unsigned long j = 0; j < atoms.size(); ++j){
				name = mdl.name(atoms[j]); element = name[0];
				res_record[resname].insert(mdl.T(atoms[j]));
				if ((name=="N") || (name=="CA") || (name=="C") || (name=="O")){ // main chain atom
					mc_record[resname].insert(mdl.T(atoms[j]));
				} else {
					sc_record[resname].insert(mdl.T(atoms[j]));
					if (element == 'C'){
						sc_nonpolar_record[resname].insert(mdl.T(atoms[j]));
					} else {
						sc_polar_record[resname].insert(mdl.T(atoms[j]));
					} // end if
				} // end if
			} // end for
			// cout<< " Done A residue" <<endl;
		} // end for
		// cout << "fout started" <<endl;
		ofstream fout; fout.open(output_fname.c_str());
		fout << "# chain:residue\tall-atom\tall-atom(stdev)\tMC-atom\tMC-atom(stdev)\tSC-atom\tSC-atom(stdev)\tSC-polar-atom\tSC-polar-atom(stdev)\tSC-nonpolar-atom\tSC-nonpolar-atom(stdev)" << endl;
		for (unsigned long i = 0; i < residue_list.size(); ++i){
			resname = residue_list[i];
			res_record[resname].consolidate(); 
			mc_record[resname].consolidate(); 
			sc_record[resname].consolidate(); 
			sc_polar_record[resname].consolidate();  
			sc_nonpolar_record[resname].consolidate();

			fout << resname << "\t" << res_record[resname].res_type() << "\t" << check_value(round_double(res_record[resname].get_mean(),2)) << "\t" << check_value(round_double(res_record[resname].get_stdev(),2)) << "\t" << check_value(round_double(mc_record[resname].get_mean(),2)) << "\t" << check_value(round_double(mc_record[resname].get_stdev(),2)) << "\t" << check_value(round_double(sc_record[resname].get_mean(),2)) << "\t" << check_value(round_double(sc_record[resname].get_stdev(),2)) << "\t" << check_value(round_double(sc_polar_record[resname].get_mean(),2)) << "\t" << check_value(round_double(sc_polar_record[resname].get_stdev(),2)) << "\t" << check_value(round_double(sc_nonpolar_record[resname].get_mean(),2)) << "\t" << check_value(round_double(sc_nonpolar_record[resname].get_stdev(),2)) << endl;
		} // end for
		fout.close(); fout.clear();
		// cout << "fout done" <<endl;

		string res;
		map <string, double> output;
		for (unsigned long i = 0; i < residue_list.size(); ++i){
			res = residue_list[i];
			output[res] = atof(check_value(round_double(res_record[res].get_mean(),2)).c_str());
		} // end for
		return output;

	} // end assign

	
	map <string, double> assign_cif(string input_cif, string output_fname){
		CIF mdl = CIF(input_cif, keywords);
		for (unsigned long i = 0; i < mdl.size(); ++i){
			resname = mdl.chainID(i)+":"+mdl.resSeq(i);
			if ((is_element(resname, residue_list) == 0)&& split(resname, ":").size() == 2){
				residue_list.push_back(resname);
			} // end if
		} // end for
		// cout<<"1"<<endl;
		for (unsigned long i = 0; i < residue_list.size(); ++i){
			// cout<< i << " " << residue_list.size() <<endl;
			resname = residue_list[i];
			// cout<<"resname "<< resname <<endl;

			chain_i = split(residue_list[i], ":")[0];
			// cout<<"chain_i "<< chain_i << endl;

			seq_i = split(residue_list[i], ":")[1];
			// cout<<"seq_i "<< seq_i <<endl;

			atoms = mdl.residue(make_pair(chain_i, seq_i));
			// cout<<"atoms "<< atoms.size() <<endl;

			restype = mdl.resName(atoms[0]);
			// cout<<"restype "<< restype<<endl;

			// cout << "resname: " << resname << " restype: " << restype << " atoms: " << atoms.size() << " chain: " << chain_i << " seq: " << seq_i << endl;

			// begin updating //
			res_record.insert(make_pair(resname, depth_recorder()));
			res_record[resname].set_restype(restype);

			mc_record.insert(make_pair(resname, depth_recorder()));
			mc_record[resname].set_restype(restype);

			sc_record.insert(make_pair(resname, depth_recorder()));
			sc_record[resname].set_restype(restype);

			sc_polar_record.insert(make_pair(resname, depth_recorder()));
			sc_polar_record[resname].set_restype(restype);

			sc_nonpolar_record.insert(make_pair(resname, depth_recorder()));
			sc_nonpolar_record[resname].set_restype(restype);
			// cout << "Done with assignments problem is in for loop"<<endl;
			for (unsigned long j = 0; j < atoms.size(); ++j){
				name = mdl.name(atoms[j]); element = name[0];
				res_record[resname].insert(mdl.T(atoms[j]));
				if ((name=="N") || (name=="CA") || (name=="C") || (name=="O")){ // main chain atom
					mc_record[resname].insert(mdl.T(atoms[j]));
				} else {
					sc_record[resname].insert(mdl.T(atoms[j]));
					if (element == 'C'){
						sc_nonpolar_record[resname].insert(mdl.T(atoms[j]));
					} else {
						sc_polar_record[resname].insert(mdl.T(atoms[j]));
					} // end if
				} // end if
			} // end for
			// cout<< " Done A residue" <<endl;
		} // end for
		// cout << "fout started" <<endl;
		// cout<<"2"<<endl;

		ofstream fout; fout.open(output_fname.c_str());
		fout << "# chain:residue\tall-atom\tall-atom(stdev)\tMC-atom\tMC-atom(stdev)\tSC-atom\tSC-atom(stdev)\tSC-polar-atom\tSC-polar-atom(stdev)\tSC-nonpolar-atom\tSC-nonpolar-atom(stdev)" << endl;
		for (unsigned long i = 0; i < residue_list.size(); ++i){
			resname = residue_list[i];
			res_record[resname].consolidate(); 
			mc_record[resname].consolidate(); 
			sc_record[resname].consolidate(); 
			sc_polar_record[resname].consolidate();  
			sc_nonpolar_record[resname].consolidate();

			fout << resname << "\t" << res_record[resname].res_type() << "\t" << check_value(round_double(res_record[resname].get_mean(),2)) << "\t" << check_value(round_double(res_record[resname].get_stdev(),2)) << "\t" << check_value(round_double(mc_record[resname].get_mean(),2)) << "\t" << check_value(round_double(mc_record[resname].get_stdev(),2)) << "\t" << check_value(round_double(sc_record[resname].get_mean(),2)) << "\t" << check_value(round_double(sc_record[resname].get_stdev(),2)) << "\t" << check_value(round_double(sc_polar_record[resname].get_mean(),2)) << "\t" << check_value(round_double(sc_polar_record[resname].get_stdev(),2)) << "\t" << check_value(round_double(sc_nonpolar_record[resname].get_mean(),2)) << "\t" << check_value(round_double(sc_nonpolar_record[resname].get_stdev(),2)) << endl;
		} // end for
		fout.close(); fout.clear();
		// cout << "fout done" <<endl;
		// cout<<"3"<<endl;

		string res;
		map <string, double> output;
		for (unsigned long i = 0; i < residue_list.size(); ++i){
			res = residue_list[i];
			output[res] = atof(check_value(round_double(res_record[res].get_mean(),2)).c_str());
		} // end for
		return output;

	} // end assign

};
