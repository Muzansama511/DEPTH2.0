/*
This is part of DEPTH.
DEPTH (Version: 2.0) computes the closest distance of a residue/atom to bulk solvent and predicts small molecule binding site of a protein. 
Copyright (C) 2013, Kuan Pern Tan, Nguyen Thanh Binh, Raghavan Varadarajan and M.S. Madhusudhan

DEPTH is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
DEPTH is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details.
You should have received a copy of the GNU Lesser General Public License along with DEPTH.  If not, see <http://www.gnu.org/licenses/>.
*/

// header file for buiding grid map

# include <cstdlib>
# include <vector>
# include <string>
# include <stdio.h>
# include <iostream>
# include <fstream>
using namespace std;
# include "easystring.h"

class Grid_Map{
	private:
	string line;
	double x_start, y_start, x_step, y_step, _yscale;
	unsigned long c;
	long x_index, y_index, xL, yL;
	vector <string> bufferline;
	double** M;

	public:
	Grid_Map(){} // end Grid_Map
	~Grid_Map(){}

	void read(string filename){
		ifstream fin;
		fin.open(filename.c_str());
		getline(fin, line);
		bufferline = split(line, " ");
		x_start = atof(bufferline[1].c_str());
		x_step  = atof(bufferline[2].c_str());
		y_start = atof(bufferline[3].c_str());
		y_step  = atof(bufferline[4].c_str());
		xL = atoi(bufferline[5].c_str());
		yL = atoi(bufferline[6].c_str());
		_yscale = atof(bufferline[7].c_str());
		M = new double* [yL];
		for (long i = 0; i < yL; ++i){
			M[i] = new double [xL];
		} // end for
		c = -1;
		while (!fin.eof()){
			getline(fin, line);
			if (line.size() == 0){
				continue;
			} // end if
			c = c + 1;
			bufferline = split(line, "\t");
			for (unsigned long u = 0; u < bufferline.size(); ++u){
				M[c][u] = atof(bufferline[u].c_str());
			} // end for
		} // end while
		fin.close(); fin.clear();
	} // end read

	double value(double x, double y){
		y_index = long( (y*_yscale - y_start) / y_step );
		x_index = long( (x - x_start) / x_step );
		if (y_index >= yL){
			y_index = yL - 1;
			cout << "warning: map " << y << " onto " << ((yL-1)*y_step + y_start)/_yscale << endl;
		} // end if
		if (x_index >= xL){
			x_index = xL - 1;
			cout << "warning: map " << x << " onto " << (xL-1)*x_step + x_start << endl;
		} // end if
		return M[y_index][x_index];
	} // end value

	double xstart(){
		return x_start;
	} // end fx
	double ystart(){
		return y_start;
	} // end fx
	double xstep(){
		return x_step;
	} // end fx
	double ystep(){
		return y_step;
	} // end fx
	double yscale(){
		return _yscale;
	} // end fx
	long xrange(){
		return xL;
	} // end fx
	long yrange(){
		return yL;
	} // end fx

}; // end Grid_Map
