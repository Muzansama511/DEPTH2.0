/*
This is part of DEPTH.
DEPTH (Version: 2.0) computes the closest distance of a residue/atom to bulk solvent and predicts small molecule binding site of a protein. 
Copyright (C) 2013, Kuan Pern Tan, Nguyen Thanh Binh, Raghavan Varadarajan and M.S. Madhusudhan

DEPTH is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
DEPTH is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public License along with DEPTH.  If not, see <http://www.gnu.org/licenses/>.
*/

# include <string>
# include <vector>
# include <cstdlib>
# include <fstream>
# include <sstream>
# include <stdio.h>
# include <iostream>
# include "PDB.h"
# include "CIF.h"
using namespace std;

class substitutor{
	private:
	vector <string> data, bufferline;
	string line, sol_name, element;
	long serial, resSeq, solvent_index;
	double x, y, z;

	public:
	substitutor(){}
	~substitutor(){}

	void substitute(string pdb_fname, string datafile, string outfilename){
		if (pdb_fname.find(".pdb") != string::npos){
			data.clear(); 
			PDB mdl = PDB(pdb_fname, 0, 1);
			ifstream fdata; fdata.open(datafile.c_str());
			while (!fdata.eof()){
				getline(fdata, line);
				if (line.size() == 0){
					continue;
				} // end if
				data.push_back(line);
			} // end while
			// cout<<data.size()<<endl;
			fdata.close(); fdata.clear();

			// for (unsigned long i = 0; i < mdl.size(); ++i){
			// 	bufferline = split(data[i], "\t");
			// 	mdl.set_x(i, atof(bufferline[1].c_str()));
			// 	mdl.set_y(i, atof(bufferline[2].c_str()));
			// 	mdl.set_z(i, atof(bufferline[3].c_str()));
			// } // end for
			// // mdl.write(outfilename);

			serial = long(mdl.serial(mdl.size()-1));
			resSeq = atoi(mdl.resSeq(mdl.size()-1).c_str());
			solvent_index = -1;


			ofstream fout; fout.open(outfilename.c_str(), ios::app);
			for (unsigned long i = 0; i < data.size(); ++i){
				// cout<<i<<" "<<data.size()<<endl;
				serial = serial + 1;
				solvent_index = solvent_index + 1;
				if (solvent_index % 3 == 0){
					resSeq = resSeq + 1;
					sol_name = "OW";
				} else if (solvent_index % 3 == 1){
					sol_name = "HW1";
				} else if (solvent_index % 3 == 2){
					sol_name = "HW2";
				} // end if
				element = sol_name.substr(0,1);

				bufferline = split(data[i], "\t");
				x = atof(bufferline[1].c_str());
				y = atof(bufferline[2].c_str());
				z = atof(bufferline[3].c_str());

				fout << pdb_line("HETATM", serial, sol_name, " ", "SOL", " ", num2string(resSeq), " ", x, y, z, 1.00, 2.8, element, " ");
			} // end for
			fout.close(); fout.clear();
			remove(datafile.c_str());
		} else if (pdb_fname.find(".cif") != string::npos){
		data.clear(); 
		CIF mdl = CIF(pdb_fname, 0);
		ifstream fdata; fdata.open(datafile.c_str());
		while (!fdata.eof()){
			getline(fdata, line);
			if (line.size() == 0){
				continue;
			} // end if
			data.push_back(line);
		} // end while
		fdata.close(); fdata.clear();

		// for (unsigned long i = 0; i < mdl.size(); ++i){
		// 	bufferline = split(data[i], "\t");
		// 	mdl.set_x(i, atof(bufferline[1].c_str()));
		// 	mdl.set_y(i, atof(bufferline[2].c_str()));
		// 	mdl.set_z(i, atof(bufferline[3].c_str()));
		// } // end for
		// // mdl.write(outfilename);
		
		serial = long(mdl.serial(mdl.size()-1));
		resSeq = atoi(mdl.resSeq(mdl.size()-1).c_str());
		solvent_index = -1;


		ofstream fout; fout.open(outfilename.c_str(), ios::app);
		for (unsigned long i = 0; i < data.size(); ++i){
			serial = serial + 1;
			solvent_index = solvent_index + 1;
			if (solvent_index % 3 == 0){
				resSeq = resSeq + 1;
				sol_name = "OW";
			} else if (solvent_index % 3 == 1){
				sol_name = "HW1";
			} else if (solvent_index % 3 == 2){
				sol_name = "HW2";
			} // end if
			element = sol_name.substr(0,1);

			bufferline = split(data[i], "\t");
			x = atof(bufferline[1].c_str());
			y = atof(bufferline[2].c_str());
			z = atof(bufferline[3].c_str());
			
			fout << cif_line("HETATM",serial,element,sol_name,".","SOL","A",resSeq,1,".",x,y,z,1.00,2.80,0,resSeq,"SOL","A",sol_name,1);
		} // end for
		fout.close(); fout.clear();
		remove(datafile.c_str());
	
}
}
}; // end class