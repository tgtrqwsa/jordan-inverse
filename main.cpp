#include "utils.h"
#include "utils_second.h"
#include "init.h"
#include <chrono>

int main(int argc, char* argv[]) {
    bool proverka = argc < 6 || argc > 6;
    //printf("%d\n", argc);
    if(proverka)
        return 1;

    int n = atoi(argv[1]);
    int m = atoi(argv[2]);
    int k = atoi(argv[3]);

    int num_threads;
    int nomer;
    vector<double> A = {};
    if(k == 0 && !proverka) {
        init_from_file(A, n, argv[4]);

        num_threads = atoi(argv[5]);
        nomer = atoi(argv[6]);
    }
    else {
        init(A, n, k);
        
        num_threads = atoi(argv[4]);
        nomer = atoi(argv[5]);
    }
    
    printf("n=%d, mode=%d, threads=%d\nЗадача номер %d.\n", n, k, num_threads, nomer);

    vector<double> A0 = A;
    vector<double> B = {};
    vector<double> C;

    //init(B,n,(k+1)%5);
    auto start = chrono::steady_clock::now();
    if(nomer == 1)
        treads_function(A, B, n, num_threads);
    else if(nomer == 2)
        treads_function_second(A, B, n, num_threads);
    else   
        printf("NEPRAVILNYI NOMER!!!\n");

    //multiply_matrix(A,B,C,n,num_threads);
    auto end = chrono::steady_clock::now();

    auto passed = chrono::duration_cast<chrono::milliseconds>(end - start);

    printf("%lld\n", (long long)passed.count());

    //print_matrix(A,n,n,m);

    double res = nevyzka(A0, B, n);
    printf("невязка = %e\n", res);

    //multiply_matrix(A0,B,C,n,num_threads);

    // print_matrix(A0,n,n,m);
    // print_matrix(B,n,n,m);
    // print_matrix(C,n,n,m);
    return 0;
}