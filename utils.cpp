#include "utils.h"
#include <pthread.h>
#include <atomic>

#define a(i,j) (A[(n)*((i) - 1) + (j) - 1])
#define b(i,j) (B[(n)*((i) - 1) + (j) - 1])
#define c(i,j) (C[(n)*((i) - 1) + (j) - 1])
#define r(i,j) (ret[(n)*((i) - 1) + (j) - 1])

const vector<double> N = {0, 0};
const double eps = 1e-200;


vector<double> unit_(int n) {
    vector<double> E(n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        E[i * n + i] = 1.0;
    }
    return E;
}

void swap_rows(vector<double>& A, int n, int k, int m) {
    if(k == m)
        return ;
    
    for(int j = 0; j < n; ++j)
        swap(A[n*(k-1) + j], A[n*(m-1) + j]);
}

void print_matrix(vector<double>& A, int l, int n, int m) {
    if(A.size() != (size_t)(l*n)) {
        printf("nepravilnaya matrix\n");
        return ;
    }
    int rows = (m < l) ? m : l;
    int cols = (m < n) ? m : n;
    for(int i = 1;i<=rows;i++) {
        for(int j = 1;j<cols;j++) {
            printf("%f ", a(i, j));
        }
        if(cols > 0)
            printf("%f\n", a(i, cols));
        else
            printf("\n");
    }
    printf("\n");
}

vector<double> multiply_matrix(vector<double>& A, vector<double>& B, int n) {
    vector<double> ret(n * n, 0.0);
    for(int i = 1; i <= n; ++i) {
        for(int j = 1; j <= n; ++j) {
            double sum = 0.0;
            for(int k = 1; k <= n; ++k)
                sum += a(i, k) * b(k, j);
            r(i, j) = sum;
        }
    }
    return ret;
}

double nevyzka(vector<double>& A, vector<double>& B, int n) {
    if(A.size() != (size_t)(n * n) || B.size() != (size_t)(n * n))
        return -1;

    vector<double> C = multiply_matrix(A, B, n);
    double norm = 0.0;
    for(int i = 1;i <= n;i++) {
        for(int j = 1;j <= n;j++) {
            double expected = (i == j) ? 1.0 : 0.0;
            double v = abs(c(i, j) - expected);
            if(v > norm)
                norm = v;
        }
    }
    return norm;
}

struct GeneralContext {
    vector<double>& A;
    vector<double>& ret;
    int size;
    int tread_count;
    int total_threads;
    atomic<int> failed{0};

    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    pthread_cond_t cond = PTHREAD_COND_INITIALIZER;
    int arrived = 0;
    int generation = 0;

    GeneralContext(vector<double>& A, vector<double>& B, int n, int m, int total) : A(A), ret(B), size(n), tread_count(m), total_threads(total) 
    {}
};

struct Context {
    GeneralContext &gc;    
    int tread_ind;

    Context(GeneralContext &gc, int ind):gc(gc), tread_ind(ind)
    {}
};


void barrier(Context& ctx) {
    pthread_mutex_lock(&ctx.gc.lock);
    int gen = ctx.gc.generation;
    if(++ctx.gc.arrived == ctx.gc.total_threads) {
        ctx.gc.arrived = 0;
        ++ctx.gc.generation;
        pthread_cond_broadcast(&ctx.gc.cond);
    } 
    else 
        while(gen == ctx.gc.generation)
            pthread_cond_wait(&ctx.gc.cond, &ctx.gc.lock);
    
    pthread_mutex_unlock(&ctx.gc.lock);
}

void *worker_(void *args) {
    Context *ctx = (Context*) args;

    vector<double>& A = ctx->gc.A;
    vector<double>& ret = ctx->gc.ret;
    int n = ctx->gc.size;
    int m = ctx->gc.tread_count;
    int tid = ctx->tread_ind;

    int base = n / m;
    int begin, end;
    if(tid < m) {
        begin = tid * base + 1;
        end = (tid + 1) * base + 1;
    } 
    else {
        begin = m * base + 1;
        end = n + 1;
    }

    for(int k = 1;k<=n;k++) {
        if(!ctx->gc.failed && tid == 0) {
            int mrow = k;
            double mval = abs(a(k,k));
            for(int i = k+1;i<=n;i++) {
                double v = abs(a(i,k));
                if(v > mval) {
                    mrow = i;
                    mval = v;
                }
            }
            double pivo = a(mrow, k);
            if(abs(pivo) <= eps) {
                printf("Matrix is invalid.\n");
                ctx->gc.failed = 1;
            } else {
                swap_rows(A, n, k, mrow);
                swap_rows(ret, n, k, mrow);

                for(int j = k;j<=n;j++)
                    a(k, j) /= pivo;
                a(k, k) = 1.0;
                for(int j = 1;j<=n;j++)
                    r(k, j) /= pivo;
            }
        }

        barrier(*ctx);

        if(!ctx->gc.failed) {
            for(int i = begin; i < end; i++) {
                if(i == k)
                    continue;

                double coeff = a(i,k);
                for(int j = 1;j<=n;j++) {
                    a(i,j) -= coeff*a(k, j);
                    r(i,j) -= coeff * r(k, j);
                }
            }
        }

        barrier(*ctx);
    }
    return NULL;
}

void treads_function(vector<double>& A, vector<double>& B, int n, int m) {
    if(m <= 0) 
        m = 1;

    B = unit_(n);

    int thread_cvount = m + ((n % m != 0) ? 1 : 0);

    GeneralContext gc (A, B, n, m, thread_cvount);

    vector<pthread_t> threads (thread_cvount);
    vector<Context> ctxs;
    ctxs.reserve(thread_cvount);

    for(int k = 0;k<thread_cvount;k++) {
        ctxs.emplace_back(gc, k);
        pthread_create(&threads[k], NULL, worker_, &ctxs[k]);
    }

    for(int k = 0;k<thread_cvount;k++) 
        pthread_join(threads[k], NULL);

    if(gc.failed)
        B = N;
}

void function_pthread(vector<double>& A, vector<double>& B, int n, int num_threads) {
    treads_function(A, B, n, num_threads);
}