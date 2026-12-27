 // Data structures

#include <iostream>
#include <string>
#include "constants.h"
#include "objects.h"
#include <stdlib.h>

void error(const char s[])  { cerr << "Error: " << s << '\n';   exit(1); }
void error(const char s[], const char s2[])  { cerr << "Error: " << s << " " << s2 << endl; exit(1); } 
void error(const char s[], int n)   { cerr << "Error: " << s << " " << n << endl; exit(1); }

void error(string s)   
{ cerr << "Error: " << s << endl; exit(1); }

void error(string s1, string s2) 
{
  cerr << "Error: " << s1 << " " << s2 << endl; exit(1);
}
void error (string s, int n)
{
  cerr << "Error: " << s << " " << n << endl; exit(1);
}

	

  
void warning(const char* s)    { cerr << "Warning: " << s << '\n';          }
void warning(const char* s, float s2)    { cerr << "Warning: " << s << " " << s2 << endl;   }
void warning(const char* s, char* s2)    { cerr << "Warning: " << s << " " << s2 << endl;   }
void warning(char *s) { cerr << "Warning: " << s << endl; }

void warning(string s)   
{ cerr << "Error: " << s << endl; exit(1); }

void warning(string s1, string s2) 
{
  cerr << "Error: " << s1 << " " << s2 << endl; exit(1);
}
void warning (string s, int n)
{
  cerr << "Error: " << s << " " << n << endl; exit(1);
}

  

