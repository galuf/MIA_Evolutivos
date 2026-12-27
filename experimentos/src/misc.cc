#include "cran32.h"
#include "constants.h"
#include "objects.h"
#include <string>
#include <stdlib.h>
#include <iostream>
#include <fstream>
#include <math.h>

void randstring(string & inputstring, int size1, CRan32 &rnd)
{ 
  string mystring (size1, 'X');
  long value;
  for(int i=0; i<size1; i++)
    { 
      value = rnd.Next(0,99999);
      if (value >= 50000)
	mystring.at(i) = '0';
      else 
	mystring.at(i) = '1';
    }
  inputstring = mystring;
  // cout << "is" << inputstring << "." << inputstring.size()<< endl;
};

