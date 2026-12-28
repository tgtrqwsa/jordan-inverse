#pragma once

#include <vector>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <atomic>
#include "utils.h"

using namespace std;


struct GeneralContextSecond {
    vector<double>& A;
    vector<double>& ret;
    vector<int> to_swap_;
    vector<double> norms;

    int size;
    int tread_count;
    int total_threads;
    atomic<int> failed{0};

    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    pthread_cond_t cond = PTHREAD_COND_INITIALIZER;
    int arrived = 0;
    int generation = 0;

    GeneralContextSecond(vector<double>& A, vector<double>& B, int n, int m, int total) : A(A), ret(B), 
        to_swap_(n), norms(n), size(n), tread_count(m), total_threads(total) 
    {}
};

struct ContextSecond {
    GeneralContextSecond &gc;    
    int tread_ind;
    int failed = 0;
    vector<int> to_compare;

    ContextSecond(GeneralContextSecond &gc, int ind):gc(gc), tread_ind(ind), to_compare((gc.size/8) + 1)
    {}
};

void treads_function_second(vector<double>& A, vector<double>& B, int n, int m);
