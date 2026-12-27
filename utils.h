#include <vector>
#include <cmath>
#include <cstring>
#include <cstdio>

using namespace std;

void swap_rows(vector<double>& A, int n, int k, int m);

void print_matrix(vector<double>& A, int l, int n, int m);

void multiply_matrix(vector<double>& A, vector<double>& B,vector<double>& C, int n, int m);

double nevyzka(vector<double>& A, vector<double>& B, int n);

void function_pthread(vector<double>& A, vector<double>& B, int n, int num_threads);

void* worker_(void* args);
void treads_function(vector<double>& A, vector<double>& B, int n, int m);


