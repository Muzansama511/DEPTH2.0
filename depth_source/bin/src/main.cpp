/*
DEPTH (Version: 2.0) computes the closest distance of a residue/atom to bulk solvent and predicts small molecule binding site of a protein. 
Copyright (C) 2013, Kuan Pern Tan, Nguyen Thanh Binh, Raghavan Varadarajan and M.S. Madhusudhan

DEPTH (Version: 3.0) computes membrane depth as well given membrane space designated by atoms of DUM residue. Additional bug fixes were done and now outputs for PDBs of all sizes.
By Deep Shah, 2025 - deep.viren_shah@students.iiserpune.ac.in

DEPTH is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
DEPTH is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public License along with DEPTH.  If not, see <http://www.gnu.org/licenses/>.
*/

// main program to link and run depth program

# include <cstdlib>
# include <iostream>
# include <string>
# include <vector>
# include <map>
# include <fstream>
# include <sstream>
# include <stdio.h>
# include <math.h>
# include <string.h>
#ifdef _OPENMP
# include <omp.h>
#endif
using namespace std;


// user defined libraries
# include "install_dir.h"
# include "PDB.h"
# include "CIF.h"
# include "easystring.h"
# include "easyoption.h"
# include "shorthand.h"
# include "depth.h"
# include "extract_info.h"
# include "substitutor.h"


int main(int argc,char* argv[]){
	// --- GET INPUT PARAMETERS ---
	// step 0: use current time as job identifier
	// cout<<"hello first";
	// cout<<"Hello"<<endl;
	time_t seconds = time (NULL); stringstream ss; ss << seconds; string job_name_tmp = ss.str();
	string job_name = job_name_tmp.substr(job_name_tmp.size()-6,6);
	ofstream flog; flog.open((job_name+".log").c_str()); // log file
	flog << "job id: " << job_name << endl;
	// step 1: get input from user
	// step 1.1: prlong instruction
	if (argc == 1){
		cout << "Calculate atomic depth for an input pdb file. Can also perform membrane depth calculations for membrane files (see make_depth_db_module.py)" << endl;
		cout << "OPTION\n-i input.pdb \n-o output \n-n iteration-number (Default 25) \n-survive minimum-number-of-neighbouring-solvent (Default 2) \n-keep minimally-solvated-models-filename (Default NULL) \n-cav cavity-solvent-filename (Default NULL) \n-cavity cavity-size (Default 4.2)  \n-w solvent_box.pdb (Default "+LIB_DIR+"/water_models/spc216.pdb) \n-box_x length of solvation box in x-dimenson (Default 19)\n-box_y length of solvation box in y-dimension (Default 19)\n-box_z length of solvation box in z-dimension (Default 19)\n-sol_diameter solvent-diameter (Default 2.8) \n-clash_dist vdw-distance(solvent, solute) (Default 2.6)\n-thread number-of-threads" << endl;
		exit(1);
	} // end if
	// step 1.2: define parser for parameters
	option parser;
	parser.set_arg("-i","input","");
	parser.set_arg("-o","output","");
	parser.set_arg("-n","iteration","25");
	parser.set_arg("-w","water_model", LIB_DIR+"/water_models/spc216.pdb");
	parser.set_arg("-box_x","box_x","19");
	parser.set_arg("-box_y","box_y","19");
	parser.set_arg("-box_z","box_z","19");
	parser.set_arg("-sol_diameter","sol_diameter","2.8");
	parser.set_arg("-clash_dist","clash_dist","2.6");
	parser.set_arg("-cavity","cavity","4.2");
	parser.set_arg("-survive","survival_n","2");
	parser.set_arg("-keep","min_sol_name","");
	parser.set_arg("-cav","cav_sol_name","");
	parser.set_arg("-thread","thread","2");
	// parser.set_arg("-memb", "perform_membrane_depth","0");
	// step 1.3: parse the command line input
	parser.parse(argc,argv);
	// step 1.4: assign input parameters
	string infilename = parser.value("input");
	string outfilename = parser.value("output");
	// static unsigned long preform_memb = atoi(parser.value("perform_membrane_depth").c_str());
	if (infilename == ""){
		cerr << "please provide input file (pdb file)" << endl;
		exit(1);
	} else if (outfilename == ""){
		cerr << "please provide output file name" << endl;
		exit(1);
	} // end if
	// cout<<"This is done"<<endl;
	static unsigned long iteration_n = atoi(parser.value("iteration").c_str());
	static unsigned long survival_n = atoi(parser.value("survival_n").c_str());
	string water_model = parser.value("water_model");
	static double radius_w = atof(parser.value("sol_diameter").c_str())/2;
	static double clash_dist = atof(parser.value("clash_dist").c_str());
	static double cavity = atof(parser.value("cavity").c_str());
	string min_sol_name = parser.value("min_sol_name");
	string cav_sol_name = parser.value("cav_sol_name");
	static double unit_box_x = atof(parser.value("box_x").c_str());
	static double unit_box_y = atof(parser.value("box_y").c_str());
	static double unit_box_z = atof(parser.value("box_z").c_str());
	static unsigned long thread = atoi(parser.value("thread").c_str());
	// cout<<"This is done as well"<<endl;

	// step 2: read pdb for solute atom
	string line, bufferfname1, bufferfname2;
	vector <string> keywords; // decide what entry to read
	keywords.push_back("ATOM"); // protein atom included by default
	// if (preform_memb==1){
	// 	keywords.push_back("HETATM");
	// };
	
	if (infilename.find(".cif") != string::npos) {
		// cout<<"CIF has problems?"<<endl;

		CIF mdl_in = CIF(infilename, keywords);
		// cout<<"CIF has problems"<<endl;
		vector<string> atm_name = mdl_in.name();
	vector <string> res_name = mdl_in.resName();
	vector <string> atoms = mdl_in.atom();
	int i = 0;
	// vector <long> non_memb_atm(atm_name.size());
	// cout<< endl<< atm_name.size() <<endl;
	long* non_memb_atm = new long [atm_name.size()];
	unsigned long non_dum_atoms = 0;
	for (auto x :atm_name){
		// cout <<x << ' ' << res_name[i] << endl;
		non_dum_atoms+=1;
		if (res_name[i].rfind("DU",0)==0){
			non_dum_atoms -=1;
			// if (x == "N"){
			// 	inner_memb.push_back(1);
			// 	outer_memb.push_back(0);
			// } else if (x == "O"){
			// 	inner_memb.push_back(0);
			// 	outer_memb.push_back(1);
			// }
			non_memb_atm[i] = 0;
		} //end if
		else {
			non_memb_atm[i] = 1;
		}

		// inner_memb.push_back(0);
		// outer_memb.push_back(0);
		i+=1;
	}
	// cout<< endl<< "mallocing done" <<endl;

	
	unsigned long atom_number = mdl_in.size();
	// for (long i=0;i<atom_number;i++){
	// 	if (atm_name[i]=="CX"){
	// 		continue;
	// 	}
	// 	// cout << atm_name[i] << ' '<< non_memb_atm[i]<<endl;
	// }
	// // cout << non_dum_atoms<< ' ' << atom_number<< endl;
	// exit(1);
	// atom_number = non_dum_atoms;
	// exit(1);
	double** x = new double* [iteration_n]; // note: dynamic memory allocation is used here to support large protein file
	double** y = new double* [iteration_n];
	double** z = new double* [iteration_n];
	long** non_memb_atm_iter = new long* [iteration_n];
	
	double* x_static = new double [atom_number]; // static copy of PDB coordinates
	double* y_static = new double [atom_number];
	double* z_static = new double [atom_number];
	// cout<<"hello second";

	for (unsigned long i = 0; i < atom_number; ++i){
		x_static[i] = mdl_in.x(i); y_static[i] = mdl_in.y(i); z_static[i] = mdl_in.z(i);
	} // end for
	flog << "read solute atoms, totaling " << atom_number << " atoms" << endl;

	// step 3: read solvent model
	vector <string> solvent_keywords; solvent_keywords.push_back("ATOM");
	PDB sol_mdl = PDB(water_model, keywords);
	unsigned long solvent_number = sol_mdl.size();
	// cout<<endl<<solvent_number<<endl;
	// double xw[iteration_n][solvent_number], yw[iteration_n][solvent_number], zw[iteration_n][solvent_number];
	
	double** xw = new double* [iteration_n];
	double** yw = new double* [iteration_n];
	double** zw = new double* [iteration_n];
	
	for (unsigned long i = 0; i < iteration_n; ++i){
		xw[i] = new double [solvent_number];
		yw[i] = new double [solvent_number];
		zw[i] = new double [solvent_number];

	} // end for
	for (unsigned long i = 0; i < solvent_number; ++i){
		
		xw[0][i] = sol_mdl.x(i); yw[0][i] = sol_mdl.y(i); zw[0][i] = sol_mdl.z(i);
	} // end for
	for (unsigned long i = 1; i < iteration_n; ++i){
		memcpy(xw[i], xw[0], solvent_number*sizeof(double)); 
		memcpy(yw[i], yw[0], solvent_number*sizeof(double)); 
		memcpy(zw[i], zw[0], solvent_number*sizeof(double)); 
	} // end for

	// --- RUN DEPTH ALGORITHM ---
	// step 0: prepare parameters and memory block for calculation
	map <long,string> dimension;
	dimension[0] = "xy"; dimension[1] = "xz"; dimension[2] = "yz";
	static double sol_diameter = 2*radius_w;
	double random_translation[iteration_n], random_rotation[iteration_n]; long random_axis[iteration_n];

//	double** depth_one = new double* [iteration_n]; // working memory for atomic depth
//	double*  ave_depth = new double  [atom_number]; // average of depth
//	double*  std_depth = new double  [atom_number]; // std of depth
	// cout<<"hello third";
	// exit(1);
	double **depth_one = new double *[iteration_n]; // working memory for atomic depth
	for (unsigned int i = 0; i < iteration_n; i++) {
		depth_one[i] = nullptr;  // Initialize pointers to null
	}
	double *ave_depth = new double[atom_number];  // Use dynamic allocation for large arrays
	double *std_depth = new double[atom_number];
	for (unsigned long i = 0; i < atom_number; i++) {
		ave_depth[i] = 0.0;
		std_depth[i] = 0.0;
	}

	depth_run instance[iteration_n]; // chare array
	// step 1: assign parameter to each chare
	for (unsigned long i = 0; i < iteration_n; ++i){
		random_translation[i] = rand()/double(RAND_MAX)*sol_diameter*2 - sol_diameter;
		random_rotation[i] = rand()/double(RAND_MAX)*360;
		random_axis[i] = (long)(rand()/double(RAND_MAX)*3);
		instance[i].set_atom_number(atom_number);
		instance[i].set_solvent_number(solvent_number);
		instance[i].set_label(i, job_name);
		instance[i].initialize_box(6); // cut-off for cell list algorithm
		instance[i].set_parameter(survival_n, cavity, dimension[random_axis[i]], random_rotation[i], random_translation[i], radius_w, clash_dist, min_sol_name, cav_sol_name, unit_box_x, unit_box_y, unit_box_z,infilename);
		// exit(1);
		
	} // end for
	// step 2: run simulations
	// cout<<"hello fourth";
	// thread = 1;
#ifdef _OPENMP
	omp_set_num_threads(thread);
	# pragma omp parallel for
#else
	(void)thread;
#endif
	for (unsigned long i = 0; i < iteration_n; ++i){ // every char
		depth_one[i] = new double [atom_number]; // get working memory
		x[i] = new double [atom_number]; memcpy(x[i], x_static, atom_number*sizeof(double)); // coordinates memory
		y[i] = new double [atom_number]; memcpy(y[i], y_static, atom_number*sizeof(double));
		z[i] = new double [atom_number]; memcpy(z[i], z_static, atom_number*sizeof(double));
		non_memb_atm_iter[i] = new long [atom_number]; memcpy(non_memb_atm_iter[i], non_memb_atm, atom_number*sizeof(long));
		instance[i].get_depth(depth_one[i], x[i],y[i],z[i],xw[i],yw[i],zw[i],non_memb_atm_iter[i]); // and run
		// cout<<"yo is the the prblm"<<endl;
		// exit(1);

		for (unsigned long a = 0; a < atom_number; ++a){ // update output from char
			ave_depth[a] = ave_depth[a] + depth_one[i][a];
			std_depth[a] = std_depth[a] + depth_one[i][a]*depth_one[i][a];
		} // end for

		delete[] x[i]; delete[] y[i]; delete[] z[i]; delete[] depth_one[i]; delete[] non_memb_atm_iter[i]; // free memory
	} // end for
	delete[] depth_one; // free memory
	delete[] x; delete[] y; delete[] z;
	delete[] x_static; delete[] y_static; delete[] z_static;
	delete[] non_memb_atm;
	// step 2.1: consolidate data
	for (unsigned long a = 0; a < atom_number; ++a){
		ave_depth[a] = ave_depth[a] / iteration_n;
		std_depth[a] = sqrt(((std_depth[a]/iteration_n) - ave_depth[a]*ave_depth[a]));
	} // end for
	// cout<<"hello fifth";

	// --- OUTPUT ---
	// step 1: output colorized (atomic) CIF and atomic depth
	bufferfname1 = outfilename+"_atomic_depth.cif"; bufferfname2 = outfilename+"_atomic.depth"; // filename
	CIF mdl = CIF(infilename, keywords); //Need to make a write method then convert this to CIF
	ofstream fatom ; fatom.open(bufferfname2.c_str());
	fatom << "index\tresidue\tatom-type\tmean(depth)\tstdev(depth)" << endl;
	// cout<<mdl.size()<<endl;
	for (unsigned long i = 0; i < mdl.size(); ++i){
		mdl.set_T(i, ave_depth[i]);
		// cout<<mdl.serial(i)<<" "<<mdl.chainID(i)<<":"<<mdl.resSeq(i)<<" "<<mdl.name(i)<<" "<<round_double(ave_depth[i],2)<<" "<<round_double(std_depth[i],2)<<endl;
		fatom << mdl.serial(i) << "\t" << mdl.chainID(i) << ":" << mdl.resSeq(i) << "\t" << mdl.name(i) << "\t" << num2string(round_double(ave_depth[i],2)) << "\t" << num2string(round_double(std_depth[i],2)) << endl;
	} // end for
	// for (long i = 0; i <mdl.size();i++){
	// 	cout<< mdl.resSeq(i)<<" "<<mdl.T(i)<<" "<<ave_depth[i]<<endl;
	// }
	mdl.write(bufferfname1);
	fatom.close(); fatom.clear();
	// step 2: output colorized (residue) PDB and residue depth
	// cout << endl << "before residue"<< endl;
	bufferfname1 = outfilename+"_residue_depth.cif"; bufferfname2 = outfilename+"_residue.depth";
	depth_assigner assigner; // assign atoms to its residue
	// cout<< "i think theres some problem with the assigner"<<endl;
	map <string, double> residue_depth = assigner.assign_cif(outfilename+"_atomic_depth.cif", bufferfname2); //NEED TO CHANGE THIS
	// cout<< "no problem with the assigner"<<endl;	
	CIF mdl_depth = CIF(infilename, keywords);
	for (unsigned long i = 0; i < mdl_depth.size(); ++i){
		
		// cout << i << " " << mdl_depth.chainID(i) << ":" << mdl_depth.resSeq(i) << " " << residue_depth[mdl_depth.chainID(i)+":"+mdl_depth.resSeq(i)] << endl;
		mdl.set_T(i, residue_depth[mdl.chainID(i)+":"+mdl.resSeq(i)]);
	} // end for
	mdl.write(bufferfname1);
	// cout << endl << "after residue"<<endl;

	// cout<<"hello sixth";

	// --- LOG FILE ---
	// step 1: combine log files from iterations
	ifstream bitflog;
	for (unsigned long i = 0; i < iteration_n; ++i){
		bitflog.open((job_name+"-iter"+num2string(i)).c_str());
		flog << endl << "iteration: " << i+1 << endl;
		while (!bitflog.eof()){
			getline(bitflog, line);
			flog << line << endl;
		} // end while
		bitflog.close(); bitflog.clear();
		remove((job_name+"-iter"+num2string(i)).c_str()); // remove log files from individual simulation
	} // end for
	flog.close(); flog.clear();
	// step 2: keep minimal solvated models if requested
	if (min_sol_name != ""){
		substitutor S;
		for (unsigned long i = 0; i < iteration_n; ++i){
			S.substitute(bufferfname1, min_sol_name+"-"+num2string(i)+".coordinates", min_sol_name+"-"+num2string(i)+".cif");
		} // end for
	} // end if

	if (cav_sol_name != ""){
		substitutor S;
		for (unsigned long i = 0; i < iteration_n; ++i){
			S.substitute(bufferfname1, cav_sol_name+"-"+num2string(i)+".coordinates", cav_sol_name+"-"+num2string(i)+".cif");
		} // end for
	} // end if
	// cout<<"hello seventh";

	delete[] ave_depth;
	delete[] std_depth;



	} else {
	PDB mdl_in = PDB(infilename, keywords);
	vector<string> atm_name = mdl_in.name();
	vector <string> res_name = mdl_in.resName();
	vector <string> atoms = mdl_in.atom();
	int i = 0;
	// vector <long> non_memb_atm(atm_name.size());
	// cout<< endl<< atm_name.size() <<endl;
	long* non_memb_atm = new long [atm_name.size()];
	unsigned long non_dum_atoms = 0;
	for (auto x :atm_name){
		// // cout <<x << ' ' << res_name[i] << endl;
		non_dum_atoms+=1;
		if (res_name[i].rfind("DU",0)==0){
			non_dum_atoms -=1;
			// if (x == "N"){
			// 	inner_memb.push_back(1);
			// 	outer_memb.push_back(0);
			// } else if (x == "O"){
			// 	inner_memb.push_back(0);
			// 	outer_memb.push_back(1);
			// }
			non_memb_atm[i] = 0;
		} //end if
		else {
			non_memb_atm[i] = 1;
		}

		// inner_memb.push_back(0);
		// outer_memb.push_back(0);
		i+=1;
	}
	// cout<< endl<< "mallocing done" <<endl;

	
	unsigned long atom_number = mdl_in.size();
	// for (long i=0;i<atom_number;i++){
	// 	if (atm_name[i]=="CX"){
	// 		continue;
	// 	}
	// 	// cout << atm_name[i] << ' '<< non_memb_atm[i]<<endl;
	// }
	// // cout << non_dum_atoms<< ' ' << atom_number<< endl;
	// exit(1);
	// atom_number = non_dum_atoms;
	// exit(1);
	double** x = new double* [iteration_n]; // note: dynamic memory allocation is used here to support large protein file
	double** y = new double* [iteration_n];
	double** z = new double* [iteration_n];
	long** non_memb_atm_iter = new long* [iteration_n];
	
	double* x_static = new double [atom_number]; // static copy of PDB coordinates
	double* y_static = new double [atom_number];
	double* z_static = new double [atom_number];
	// cout<<"hello second";

	for (unsigned long i = 0; i < atom_number; ++i){
		x_static[i] = mdl_in.x(i); y_static[i] = mdl_in.y(i); z_static[i] = mdl_in.z(i);
	} // end for
	flog << "read solute atoms, totaling " << atom_number << " atoms" << endl;

	// step 3: read solvent model
	vector <string> solvent_keywords; solvent_keywords.push_back("ATOM");
	PDB sol_mdl = PDB(water_model, keywords);
	unsigned long solvent_number = sol_mdl.size();
	// cout<<endl<<solvent_number<<endl;
	// double xw[iteration_n][solvent_number], yw[iteration_n][solvent_number], zw[iteration_n][solvent_number];
	
	double** xw = new double* [iteration_n];
	double** yw = new double* [iteration_n];
	double** zw = new double* [iteration_n];
	
	for (unsigned long i = 0; i < iteration_n; ++i){
		xw[i] = new double [solvent_number];
		yw[i] = new double [solvent_number];
		zw[i] = new double [solvent_number];

	} // end for
	for (unsigned long i = 0; i < solvent_number; ++i){
		
		xw[0][i] = sol_mdl.x(i); yw[0][i] = sol_mdl.y(i); zw[0][i] = sol_mdl.z(i);
	} // end for
	for (unsigned long i = 1; i < iteration_n; ++i){
		memcpy(xw[i], xw[0], solvent_number*sizeof(double)); 
		memcpy(yw[i], yw[0], solvent_number*sizeof(double)); 
		memcpy(zw[i], zw[0], solvent_number*sizeof(double)); 
	} // end for

	// --- RUN DEPTH ALGORITHM ---
	// step 0: prepare parameters and memory block for calculation
	map <long,string> dimension;
	dimension[0] = "xy"; dimension[1] = "xz"; dimension[2] = "yz";
	static double sol_diameter = 2*radius_w;
	double random_translation[iteration_n], random_rotation[iteration_n]; long random_axis[iteration_n];

//	double** depth_one = new double* [iteration_n]; // working memory for atomic depth
//	double*  ave_depth = new double  [atom_number]; // average of depth
//	double*  std_depth = new double  [atom_number]; // std of depth
	// cout<<"hello third";
	// exit(1);
	double **depth_one = new double *[iteration_n]; // working memory for atomic depth
	for (unsigned int i = 0; i < iteration_n; i++) {
		depth_one[i] = nullptr;  // Initialize pointers to null
	}
	double *ave_depth = new double[atom_number];  // Use dynamic allocation for large arrays
	double *std_depth = new double[atom_number];
	for (unsigned long i = 0; i < atom_number; i++) {
		ave_depth[i] = 0.0;
		std_depth[i] = 0.0;
	}

	depth_run instance[iteration_n]; // chare array
	// step 1: assign parameter to each chare
	for (unsigned long i = 0; i < iteration_n; ++i){
		random_translation[i] = rand()/double(RAND_MAX)*sol_diameter*2 - sol_diameter;
		random_rotation[i] = rand()/double(RAND_MAX)*360;
		random_axis[i] = (long)(rand()/double(RAND_MAX)*3);
		instance[i].set_atom_number(atom_number);
		instance[i].set_solvent_number(solvent_number);
		instance[i].set_label(i, job_name);
		instance[i].initialize_box(6); // cut-off for cell list algorithm
		instance[i].set_parameter(survival_n, cavity, dimension[random_axis[i]], random_rotation[i], random_translation[i], radius_w, clash_dist, min_sol_name, cav_sol_name, unit_box_x, unit_box_y, unit_box_z,infilename);
		// exit(1);
		
	} // end for
	// step 2: run simulations
	// cout<<"hello fourth";
	// thread = 1;
#ifdef _OPENMP
	omp_set_num_threads(thread);
	# pragma omp parallel for
#else
	(void)thread;
#endif
	for (unsigned long i = 0; i < iteration_n; ++i){ // every char
		depth_one[i] = new double [atom_number]; // get working memory
		x[i] = new double [atom_number]; memcpy(x[i], x_static, atom_number*sizeof(double)); // coordinates memory
		y[i] = new double [atom_number]; memcpy(y[i], y_static, atom_number*sizeof(double));
		z[i] = new double [atom_number]; memcpy(z[i], z_static, atom_number*sizeof(double));
		non_memb_atm_iter[i] = new long [atom_number]; memcpy(non_memb_atm_iter[i], non_memb_atm, atom_number*sizeof(long));
		instance[i].get_depth(depth_one[i], x[i],y[i],z[i],xw[i],yw[i],zw[i],non_memb_atm_iter[i]); // and run
		// cout<<"yo is the the prblm"<<endl;
		// exit(1);

		for (unsigned long a = 0; a < atom_number; ++a){ // update output from char
			ave_depth[a] = ave_depth[a] + depth_one[i][a];
			std_depth[a] = std_depth[a] + depth_one[i][a]*depth_one[i][a];
		} // end for

		delete[] x[i]; delete[] y[i]; delete[] z[i]; delete[] depth_one[i]; delete[] non_memb_atm_iter[i]; // free memory
	} // end for
	delete[] depth_one; // free memory
	delete[] x; delete[] y; delete[] z;
	delete[] x_static; delete[] y_static; delete[] z_static;
	delete[] non_memb_atm;
	// step 2.1: consolidate data
	for (unsigned long a = 0; a < atom_number; ++a){
		ave_depth[a] = ave_depth[a] / iteration_n;
		std_depth[a] = sqrt(((std_depth[a]/iteration_n) - ave_depth[a]*ave_depth[a]));
	} // end for
	// cout<<"hello fifth";

	// --- OUTPUT ---
	// step 1: output colorized (atomic) PDB and atomic depth
	bufferfname1 = outfilename+"_atomic_depth.pdb"; bufferfname2 = outfilename+"_atomic.depth"; // filename
	PDB mdl = PDB(infilename, keywords);
	ofstream fatom ; fatom.open(bufferfname2.c_str());
	fatom << "index\tresidue\tatom-type\tmean(depth)\tstdev(depth)" << endl;
	for (unsigned long i = 0; i < mdl.size(); ++i){
		mdl.set_T(i, ave_depth[i]);
		fatom << mdl.serial(i) << "\t" << mdl.chainID(i) << ":" << mdl.resSeq(i) << "\t" << mdl.name(i) << "\t" << num2string(round_double(ave_depth[i],2)) << "\t" << num2string(round_double(std_depth[i],2)) << endl;
	} // end for
	mdl.write(bufferfname1);
	fatom.close(); fatom.clear();
	// step 2: output colorized (residue) PDB and residue depth
	// cout << endl << "before residue"<< endl;
	bufferfname1 = outfilename+"_residue_depth.pdb"; bufferfname2 = outfilename+"_residue.depth";
	depth_assigner assigner; // assign atoms to its residue
	// cout<< "i think theres some problem with the assigner"<<endl;
	map <string, double> residue_depth = assigner.assign(outfilename+"_atomic_depth.pdb", bufferfname2);
	// cout<< "no problem with the assigner"<<endl;	
	PDB mdl_depth = PDB(infilename, keywords);
	for (unsigned long i = 0; i < mdl_depth.size(); ++i){
		
		// cout << i << " " << mdl_depth.chainID(i) << ":" << mdl_depth.resSeq(i) << " " << residue_depth[mdl_depth.chainID(i)+":"+mdl_depth.resSeq(i)] << endl;
		mdl.set_T(i, residue_depth[mdl.chainID(i)+":"+mdl.resSeq(i)]);
	} // end for
	mdl.write(bufferfname1);
	// cout << endl << "after residue"<<endl;

	// cout<<"hello sixth";

	// --- LOG FILE ---
	// step 1: combine log files from iterations
	ifstream bitflog;
	for (unsigned long i = 0; i < iteration_n; ++i){
		bitflog.open((job_name+"-iter"+num2string(i)).c_str());
		flog << endl << "iteration: " << i+1 << endl;
		while (!bitflog.eof()){
			getline(bitflog, line);
			flog << line << endl;
		} // end while
		bitflog.close(); bitflog.clear();
		remove((job_name+"-iter"+num2string(i)).c_str()); // remove log files from individual simulation
	} // end for
	flog.close(); flog.clear();
	// step 2: keep minimal solvated models if requested
	if (min_sol_name != ""){
		substitutor S;
		for (unsigned long i = 0; i < iteration_n; ++i){
			S.substitute(bufferfname1, min_sol_name+"-"+num2string(i)+".coordinates", min_sol_name+"-"+num2string(i)+".pdb");
		} // end for
	} // end if

	if (cav_sol_name != ""){
		substitutor S;
		for (unsigned long i = 0; i < iteration_n; ++i){
			S.substitute(bufferfname1, cav_sol_name+"-"+num2string(i)+".coordinates", cav_sol_name+"-"+num2string(i)+".pdb");
		} // end for
	} // end if
	// cout<<"hello seventh";

	delete[] ave_depth;
	delete[] std_depth;}
	// set < pair <string, string> > res_lis = mdl_in.residue_list();
	
	return 0;

} // end main
