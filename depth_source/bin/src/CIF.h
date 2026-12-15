
# ifndef CIF_H
# define CIF_H

#include <iostream>
#include "easystring.h"
#include "shorthand.h"
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <cstdlib>
#include <set>
#include <stdio.h>

struct Atom {
    map<string, string> data;
};

class CIF {
public:
		
    CIF(const std::string& filename, bool read_hetero = false) {
        readFile(filename,read_hetero);
    }

    CIF(const std::string& filename, vector<string> keywords= vector<string>{"ATOM"}) { // overload
        readFile(filename,keywords);
    }

    ~CIF() {}
    

    void printAtoms() {
        for (auto& atom : atoms) {
            for (auto& entry : atom.data) {
                std::cout << entry.first << ": " << entry.second << std::endl;
            }
            std::cout << std::endl;
        }
    }

    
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
        atoms[i].data["group_PDB"] = s;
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
        atoms[i].data["label_atom_id"] = s;
		_name[i] = s;
	} // end set

	vector <string> altLoc(){
		return _altLoc;
	} // end atom()
	string altLoc(long i){
		return _altLoc[i];
	} // end atom()
	void set_altLoc(long i, string s){
        atoms[i].data["label_alt_id"] = s;
		_altLoc[i] = s;
	} // end set

	vector <string> resName(){
		return _resName;
	} // end atom()
	string resName(long i){
		return _resName[i];
	} // end atom()
	void set_resName(long i, string s){
        atoms[i].data["label_comp_id"] = s;
		_resName[i] = s;
	} // end set

	vector <string> chainID(){
		return _chainID;
	} // end atom()
	string chainID(long i){
		return _chainID[i];
	} // end atom()
	void set_chainID(long i, string s){
        atoms[i].data["label_asym_id"] = s;
		_chainID[i] = s;
	} // end set

	vector <string> resSeq(){
		return _resSeq;
	} // end atom()
	string resSeq(long i){
		return _resSeq[i];
	} // end atom()
	void set_resSeq(long i, string s){
        atoms[i].data["label_seq_id"] = s;
		_resSeq[i] = s;
	} // end set

	vector <string> iCode(){
		return _iCode;
	} // end atom()
	string iCode(long i){
		return _iCode[i];
	} // end atom()
	void set_iCode(long i, string s){
        atoms[i].data["pdbx_PDB_ins_code"] = s;
		_iCode[i] = s;
	} // end set

	vector <string> element(){
		return _element;
	} // end atom()
	string element(long i){
		return _element[i];
	} // end atom()
	void set_element(long i, string s){
        atoms[i].data["type_symbol"] = s;
		_element[i] = s;
	} // end set

	vector <string> charge(){
		return _charge;
	} // end atom()
	string charge(long i){
		return _charge[i];
	} // end atom()
	void set_charge(long i, string s){
        atoms[i].data["pdbx_formal_charge"] = s;
		_charge[i] = s;
	} // end set

	vector <double> x(){
            return _x;
	} // end atom()
	double x(long i){
		return _x[i];
	} // end atom()
	void set_x(long i, double s){
        atoms[i].data["Cartn_x"] = num2string(s);
		_x[i] = s;
	} // end set

	vector <double> y(){
            return _y;
	} // end atom()
	double y(long i){
        return _y[i];
	} // end atom()
	void set_y(long i, double s){
        atoms[i].data["Cartn_y"] = num2string(s);
		_y[i] = s;
	} // end set

	vector <double> z(){
        
            return _z;
	} // end atom()
	double z(long i){
		return _z[i];
	} // end atom()
	void set_z(long i, double s){
        atoms[i].data["Cartn_z"] = num2string(s);
		_z[i] = s;
	} // end set

	vector <double> T(){
            return _T;
	} // end atom()
	double T(long i){
		return _T[i];
	} // end atom()
	void set_T(long i, double s){
        atoms[i].data["B_iso_or_equiv"] = num2string(s);
		_T[i] = s;
	} // end set

	vector <double> occupancy(){
            return _occupancy;
	} // end atom()
	double occupancy(long i){
		return _occupancy[i];
	} // end atom()
	void set_occupancy(long i, double s){
        atoms[i].data["occupancy"] = num2string(s);
		_occupancy[i] = s;
	} // end set

	vector <long> serial(){
            return _serial;
	} // end atom()
	double serial(long i){
		return _serial[i];
	} // end atom()
	void set_serial(long i, long s){
        atoms[i].data["id"] = num2string(s);
        _serial[i] = s;
	} // end set
    
    void write(string outfilename,bool keep_dum = true){
		ofstream fout; fout.open(outfilename.c_str());
        fout<<"loop_"<<endl;
        for (auto x : column_heads_default){
            fout<<"_atom_site."<<x<<endl;
        }
		for (auto atom : atoms){
            if ((atom.data["label_comp_id"]=="DUM")  && !keep_dum){
                continue;
            }
            // cout<<atom.data["label_seq_id"]<<" " <<atom.data["B_iso_or_equiv"]<<endl;
            for (auto x : column_heads_default){
                try{
                    fout<<atom.data[x]<<" ";}
                catch (const std::out_of_range& oor) {
                    fout<<"? ";
                }
                
            }
            fout<<endl; 
		} // end for
		fout.close(); fout.clear();
	} // end write
private:
    vector <string> _atom, _name, _altLoc, _resName, _chainID, _resSeq, _iCode, _element, _charge;
    set < pair <string, string> > _residue_list;
    vector <double> _x, _y, _z, _occupancy, _T;
    vector <long> _serial;
    map < pair <string, string>, vector <long> > _residue;
    string column_heads_default[21] = {"group_PDB" ,"id" ,"type_symbol" ,"label_atom_id" ,"label_alt_id", "label_comp_id" ,"label_asym_id" ,"label_entity_id" ,"label_seq_id", "pdbx_PDB_ins_code" ,"Cartn_x" ,"Cartn_y" ,"Cartn_z", "occupancy", "B_iso_or_equiv", "pdbx_formal_charge" ,"auth_seq_id" ,"auth_comp_id" ,"auth_asym_id" ,"auth_atom_id", "pdbx_PDB_model_num"};
    string residue_20 [20] = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLU", "GLN", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"};
    map<string, string> CIF_header_to_list_conv;
    vector<string> column_headers;
    std::vector<Atom> atoms;

    void readFile(const std::string& filename, bool read_hetero) {
        std::ifstream file(filename);
        if (!file.is_open()) {
            std::cerr << "Error: Could not open file " << filename << std::endl;
            return;
        }

        std::string line;
        while (std::getline(file, line)) {
            line = trim(line);
            // cout<<line<<endl;
            
            if (line.empty() || line[0] == '#') continue; // Skip comments and empty lines
            // cout<<(line.rfind("_atom_site",0)==0) <<endl;
            
            if ((line.rfind("_atom_site.",0) == 0)) { // Starts with "_atom_site"
                // cout<<"hello";
                std::istringstream iss(line);
                std::string value;

                char del = '.';
                while (getline(iss, value, del)){
                    // cout<<value<<endl;
                    if (value!="_atom_site"){
                        column_headers.push_back(value);
                    }
                }
            }
            else if (line.find("ATOM") != std::string::npos || line.find("HETATM") != std::string::npos) {
                if (line.find("HETATM") != std::string::npos && !read_hetero) {
                    continue;
                }
                // <<"hello hello"<<endl;



                vector<string> temp;
                std::istringstream iss(line);
                string t;
  
                // Delimiter
                char del = ' ';

                // Splitting the str string by delimiter

                while (getline(iss, t, del))
                    if (t!=""){
                        temp.push_back(t);
                    }
                // cout<<column_headers.size()<<" "<< temp.size()<<endl;

                Atom atom;
                for (int i = 0; i < temp.size(); i++)
                {
                    // cout<<temp[i]<<endl;
                    try{
                        atom.data[column_headers[i]] = temp[i];
                    } catch (const std::out_of_range& oor) {
                        atom.data[column_headers[i]] = "?";                        
                    }

                }
                // cout<< atom.atomNumber << atom.atomType << atom.residueName << atom.residueNumber
                // << atom.x << atom.y << atom.z;
                if (atom.data["type_symbol"]=="H"){
                    continue;
                }
                if (atom.data["label_alt_id"]=="." || atom.data["label_alt_id"]=="A"){}else{continue;}
                // cout<<atom.data["label_seq_id"]<<" " <<atom.data["label_alt_id"]<<endl;
                atoms.push_back(atom);
                



            }
        }
            // cout<<"hello";
            // All atoms are indexed in atoms vector
            // Now we convert that into datatypes required by depth
        long count = 0;
        if (atoms.size() > 0) {
            for (auto& atom : atoms) {
                // _element.push_back(atom.data["pdbx_formal_charge"]);
                count+=1;
                string __element = atom.data["type_symbol"];
                string __altLoc = atom.data["label_alt_id"];
                // cout<<count<<" "<<__element<<endl;
                // if (__element=="H"){
                //     continue;
                // }
                // if (__altLoc=="." || __altLoc=="A"){}else{continue;}
                //

                // _serial.push_back(long(atof(line.substr(6, 11-6).c_str())));
                //

                _atom.push_back(atom.data["group_PDB"]);
                _serial.push_back(stol(atom.data["id"]));
                _name.push_back(atom.data["label_atom_id"]);
                _altLoc.push_back(atom.data["label_alt_id"]);
                _resName.push_back(atom.data["label_comp_id"]);
                _chainID.push_back(atom.data["label_asym_id"]);
                _resSeq.push_back(atom.data["label_seq_id"]);
                _iCode.push_back(atom.data["pdbx_PDB_ins_code"]);
                _x.push_back(stod(atom.data["Cartn_x"]));
                _y.push_back(stod(atom.data["Cartn_y"]));
                _z.push_back(stod(atom.data["Cartn_z"]));
                _occupancy.push_back(stod(atom.data["occupancy"]));
                _T.push_back(stod(atom.data["B_iso_or_equiv"]));
                _charge.push_back(atom.data["pdbx_formal_charge"]);
                _residue_list.insert( make_pair(atom.data["label_asym_id"], atom.data["label_seq_id"]));
                _element.push_back(atom.data["type_symbol"]);
                
            }
        for (unsigned long i = 0; i < _x.size(); ++i){
            _residue[make_pair(_chainID[i], _resSeq[i])].push_back(i);
        } // end for
        }
        file.close();
    }

    
    void readFile(const std::string& filename, vector <string> keywords) { // overload
        bool read_hetero = is_element("HETATM", keywords);
        // cout<<read_hetero<<endl;
        std::ifstream file(filename);
        if (!file.is_open()) {
            std::cerr << "Error: Could not open file " << filename << std::endl;
            return;
        }

        std::string line;
        while (std::getline(file, line)) {
            line = trim(line);
            // cout<<line<<endl;
            
            if (line.empty() || line[0] == '#') continue; // Skip comments and empty lines
            // cout<<"verdict "<<(line.rfind("_atom_site",0)==0) <<endl;
            
            if ((line.rfind("_atom_site.",0) == 0)) { // Starts with "_atom_site"
                // cout<<"hello";
                std::istringstream iss(line);
                std::string value;

                char del = '.';
                while (getline(iss, value, del)){
                    // cout<<value<<endl;
                    if (value!="_atom_site"){
                        column_headers.push_back(value);
                    }
                }
            }
            else if (line.rfind("ATOM",0) ==0 || line.rfind("HETATM",0) ==0) {
                if (line.rfind("HETATM",0) == 0 && !read_hetero) {
                    continue;
                }
                // cout<<"hello hello"<<endl;


                vector<string> temp;
                std::istringstream iss(line);
                string t;
  
                // Delimiter
                char del = ' ';

                // Splitting the str string by delimiter

                while (getline(iss, t, del))
                    if (t!=""){
                        temp.push_back(t);
                    }
                // cout<<column_headers.size()<<" "<< temp.size()<<endl;

                Atom atom;
                for (int i = 0; i < temp.size(); i++)
                {
                    // cout<<temp[i]<<endl;
                    atom.data[column_headers[i]] = temp[i];
                }
                // cout<< atom.atomNumber << atom.atomType << atom.residueName << atom.residueNumber
                // << atom.x << atom.y << atom.z;
                
                if (atom.data["type_symbol"]=="H"){
                    continue;
                }
                if (atom.data["label_alt_id"]=="." || atom.data["label_alt_id"]=="A"){}else{continue;}
                // cout<<atom.data["label_seq_id"]<<" " <<atom.data["label_alt_id"]<<endl;
                atoms.push_back(atom);
                



            }
        }
            // All atoms are indexed in atoms vector
            // Now we convert that into datatypes required by depth
        if (atoms.size() > 0) {
            for (auto& atom : atoms) {
                // _element.push_back(atom.data["pdbx_formal_charge"]);
                string __element = atom.data["type_symbol"];
                string __altLoc = atom.data["label_alt_id"];
                if (__element=="H"){
                    continue;
                }
                if (__altLoc=="." || __altLoc=="A"){}else{continue;}
                //

                // _serial.push_back(long(atof(line.substr(6, 11-6).c_str())));
                //

                _atom.push_back(atom.data["group_PDB"]);
                _serial.push_back(stol(atom.data["id"]));
                _name.push_back(atom.data["label_atom_id"]);
                _altLoc.push_back(atom.data["label_alt_id"]);
                _resName.push_back(atom.data["label_comp_id"]);
                _chainID.push_back(atom.data["label_asym_id"]);
                _resSeq.push_back(atom.data["label_seq_id"]);
                _iCode.push_back(atom.data["pdbx_PDB_ins_code"]);
                _x.push_back(stod(atom.data["Cartn_x"]));
                _y.push_back(stod(atom.data["Cartn_y"]));
                _z.push_back(stod(atom.data["Cartn_z"]));
                _occupancy.push_back(stod(atom.data["occupancy"]));
                _T.push_back(stod(atom.data["B_iso_or_equiv"]));
                _charge.push_back(atom.data["pdbx_PDB_model_num"]);
                _residue_list.insert( make_pair(atom.data["label_asym_id"], atom.data["label_seq_id"]));
                _element.push_back(atom.data["type_symbol"]);
                _charge.push_back(atom.data["pdbx_formal_charge"]);
            }
        }
        for (unsigned long i = 0; i < _x.size(); ++i){
            _residue[make_pair(_chainID[i], _resSeq[i])].push_back(i);
        } // end for
        file.close();
    }


    std::string trim(const std::string& str) {
        size_t first = str.find_first_not_of(" ");
        if (first == std::string::npos) return "";
        size_t last = str.find_last_not_of(" ");
        size_t last_n = str.find_last_not_of("\n");
        if (last_n != std::string::npos){
            last = min(last, last_n);
        }
        return str.substr(first, (last - first + 1));
    }
};

# endif