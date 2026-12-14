#include "utils.h"
#include "init.h"
#include <chrono>

int main(int argc, char* argv[]) {
    if(argc != 4 && argc != 5)
        return 1;

    int n = atoi(argv[1]);
    int m = atoi(argv[2]);
    int k = atoi(argv[3]);

    vector<double> A = {};
    if(k == 0 && (argc == 5 || argc == 4))
        init_from_file(A, n, argv[4]);

    else if(k == 0 && (argc != 5 && argc != 4))
        return 2;
    
    else 
        init(A, n, k);
    
    int num_threads = (argc == 5) ? atoi(argv[3]) : 0;
    printf("n=%d, mode=%d, threads=%d\n", n, k, num_threads);

    vector<double> A0 = A;
    vector<double> B = {};

    auto start = chrono::steady_clock::now();
    function_pthread(A, B, n, num_threads);
    auto end = chrono::steady_clock::now();

    auto passed = chrono::duration_cast<chrono::milliseconds>(end - start);

    printf("%lld\n", (long long)passed.count());

    print_matrix(B, n, n, m);

    double res = nevyzka(A0, B, n);
    printf("невязка = %e\n", res);

    return 0;
}