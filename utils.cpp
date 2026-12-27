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

struct GeneralContextMult {
    vector<double>& A;
    vector<double>& B;
    vector<double>& C;
    int size;
    int tread_count;
    int total_threads;

    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    pthread_cond_t cond = PTHREAD_COND_INITIALIZER;
    int arrived = 0;
    int generation = 0;

    GeneralContextMult(vector<double>& A, vector<double>& B, vector<double>& C, int n, int m, int total) : A(A), B(B)
                , C(C), size(n), tread_count(m), total_threads(total) 
    {}
};

struct ContextMult {
    GeneralContextMult& gcm;

    int pid;

    ContextMult(GeneralContextMult& gcm, int id) : gcm(gcm), pid(id)
    {}
};

void barrier(ContextMult& ctx) {
    pthread_mutex_lock(&ctx.gcm.lock);
    int gen = ctx.gcm.generation;
    if(++ctx.gcm.arrived == ctx.gcm.total_threads) {
        ctx.gcm.arrived = 0;
        ++ctx.gcm.generation;
        pthread_cond_broadcast(&ctx.gcm.cond);
    } 
    else 
        while(gen == ctx.gcm.generation)
            pthread_cond_wait(&ctx.gcm.cond, &ctx.gcm.lock);
    
    pthread_mutex_unlock(&ctx.gcm.lock);
}

void* multiply_worker_(void* args) {
    ContextMult* ctx = (ContextMult*) args;
    int n = ctx->gcm.size;
    vector<double>& A = ctx->gcm.A;
    vector<double>& B = ctx->gcm.B;
    vector<double>& C = ctx->gcm.C;
    int m = ctx->gcm.tread_count; 

    int pid = ctx->pid;

    int begin, end;
    if(pid<m) {
        begin = (n/m)*pid + 1;
        end = (n/m) * (pid+1);
    } 
    else {
        begin = (n/m) * m + 1;
        end = n;
    }

    for(int i = begin;i<=end;i++) 
        for(int j=1;j<=n;j++) 
            for(int k = 1;k<=n;k++) 
                c(i,j) += a(i,k) * b(j,k);

    return NULL;
}

void multiply_matrix(vector<double>& A, vector<double>& B,vector<double>& C, int n, int m) {
    C.assign(n*n, 0);
    int threads_count =m;
    
    vector<double> ret;
    ret.resize(n*n);
    for(int i = 1;i<=n;i++) 
        for(int j=1;j<=n;j++)
            r(j, i) = b(i,j);
    

    if(n%m != 0)
        threads_count++; 

    //printf("в умножении вот так: %d %d\n", m, threads_count);
    GeneralContextMult gcm(A, ret, C, n, m, threads_count);


    vector<pthread_t> threads (threads_count);
    vector<ContextMult> ctxs;
    ctxs.reserve(threads_count);

    for(int k = 0;k<threads_count;k++) {
        ctxs.emplace_back(gcm, k);
        pthread_create(&threads[k], NULL, multiply_worker_, &ctxs[k]);
    }

    for(int k = 0;k< threads_count;k++) {
        pthread_join(threads[k], NULL);
    }
}

double nevyzka(vector<double>& A, vector<double>& B, int n) {
    vector<double> C;
    multiply_matrix(A, B, C, n, 4);

    //print_matrix(C, n ,n ,n);

    double ret = 0.0;
    
    for(int i =1;i<=n;i++) {
        double temp = 0;
        for(int j = 1;j<i;j++) 
            temp+=abs(c(i,j));

        temp +=abs(c(i,i) - 1);
        for(int j =i+1;j<=n;j++)
            temp+=abs(c(i,j));

        ret = max(ret, temp);
    }

    return ret;
}

struct GeneralContext {
    vector<double>& A;
    vector<double>& ret;
    vector<int> to_swap_;

    int size;
    int tread_count;
    int total_threads;
    atomic<int> failed{0};

    pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
    pthread_cond_t cond = PTHREAD_COND_INITIALIZER;
    int arrived = 0;
    int generation = 0;

    GeneralContext(vector<double>& A, vector<double>& B, int n, int m, int total) : A(A), ret(B), 
        to_swap_(n), size(n), tread_count(m), total_threads(total) 
    {}
};

struct Context {
    GeneralContext &gc;    
    int tread_ind;
    int failed = 0;
    vector<int> to_compare;

    Context(GeneralContext &gc, int ind):gc(gc), tread_ind(ind), to_compare((gc.size/8) + 1)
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
        end = (tid + 1) * base;
    } 
    else {
        begin = m * base + 1;
        end = n;
    }

    int mrow = 0;

    // barrier(*ctx);
    // if(tid == 0) {
    //     print_matrix(A, n,n,n);
    //     printf("============\n");
    //     print_matrix(ret, n,n,n);
    //     printf("\n\n");
    // }
    // barrier(*ctx);
    for(int k = 1;k<=n;k++) {

        mrow = k;
        double mval = 0;
        for(int i = 1;i<=n;i++) {
            //printf("%d успешно добрался до %d и посмотрит сейчас %d!\n", tid, i, ctx->to_compare[(k-1)/8] & (1 << (k-1)%8));
            if((ctx->to_compare[(i-1)/8] >>((i-1)%8))& 1)
                continue;

            double v = abs(a(i,k));
            if(v > mval) {
                mrow = i;
                mval = v;
            }
        }
        ctx->to_compare[(mrow-1)/8] |= (1u << (mrow-1)%8);
        //printf("%d посмотрел %d!\n", tid,(ctx->to_compare[(mrow-1)/8] >> (mrow-1)%8) & 1);
        if(tid == 0) 
            ctx->gc.to_swap_[k-1] = mrow;

        if(mval <= eps) 
            ctx->failed = 1;
        

        //printf("%d выбрал на %d шаге %d строку, с главным значением %e!\n", tid, k, mrow, a(mrow,k));
        double pivo = a(mrow, k);
        if(!ctx->failed) {
            for(int i = begin;i <=end; i++) {
                if(i == mrow)
                    continue;

                double coeff = a(i, k)/pivo;
                for(int j = k;j<=n;j++) 
                    a(i,j) -= coeff*a(mrow, j);

                for(int j = 1;j<=n;j++) 
                    r(i,j) -= coeff * r(mrow, j);
                
            }
        }
        else {
            printf("А матрица-то -- говно\n");
            return NULL;
        }
    //         barrier(*ctx);
    // if(tid == 0) {
    //     print_matrix(A, n,n,n);
    //     printf("============\n");
    //     print_matrix(ret, n,n,n);
    //     printf("\n\n");
    // }
        barrier(*ctx);
    }

    if(tid == 0) {
        for(int i = 0;i<n;i++) {
            int j = ctx->gc.to_swap_[i];
            while(j-1 != i) {
                //printf("Поменяли местами строки %d и %d.\n", j, ctx->gc.to_swap_[j-1]);
                swap_rows(A, n, j, ctx->gc.to_swap_[j-1]);
                swap_rows(ret, n, j, ctx->gc.to_swap_[j-1]);
                swap(ctx->gc.to_swap_[j-1], j);
            }
            ctx->gc.to_swap_[i] = i +1;
        }
    }
    barrier(*ctx);

    for(int i =begin;i<=end;i++) 
        for(int j = 1;j<=n;j++) 
            r(i, j)/= a(i, i);
        
    // if(tid == 0) {
    //     print_matrix(A, n,n,n);
    //     printf("КОНЕЦ============END\n");
    //     print_matrix(ret, n,n,n);
    //     printf("\n\n");
    // }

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