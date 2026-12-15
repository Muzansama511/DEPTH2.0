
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
# include "omp.h"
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

int main(int i){
    string path = "/storage/madhu/deep/CircuitGen/3vub.cif";
    CIF reader = CIF(path,false);
    // reader.printData();
    reader.printAtoms();
    cout<<reader.size()<<endl;
    cout<<reader.atom(0)<<endl;
    return 0;
}