#include "utils_second.h"

#define a(i,j) (A[(n)*((i) - 1) + (j) - 1])
#define b(i,j) (B[(n)*((i) - 1) + (j) - 1])
#define c(i,j) (C[(n)*((i) - 1) + (j) - 1])
#define r(i,j) (ret[(n)*((i) - 1) + (j) - 1])

const vector<double> N = {0, 0};
double eps = 1e-100;

void barrier(ContextSecond& ctx) {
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


double norma_sq(vector<double>& v, int n) {
    double sum = 0;

    for(int i = 0;i<n;i++)
        sum += v[i]*v[i];
    return sum;
}

void* worker_second(void* args){
    ContextSecond* ctx = (ContextSecond*) args;

    vector<double>& A = ctx->gc.A;
    vector<double>& ret = ctx->gc.ret;
    
    int n = ctx->gc.size;
    int m = ctx->gc.tread_count;
    int tid = ctx->tread_ind;

    vector<double> temp(n);
    vector<double>& norms = ctx->gc.norms;

    int base = n / m;
    int len = n;
    int begin, end;
    if(tid < m) {
        begin = tid * base + 1;
        end = (tid + 1) * base;
    } 
    else {
        begin = m * base + 1;
        end = n;
    }

    for(int k = 1;k<=n-1;k++) {
        for(int i = 0;i<=n-k;i++) 
            temp[i] = a(k+i, k);

        norms[k-1] = sqrt(norma_sq(temp, n - k + 1));
        if(norms[k-1] < eps) {
            barrier(*ctx);
            continue;
        }
            
        double norm = norms[k-1]*norms[k-1] - temp[0]*temp[0];
        temp[0] -= norms[k-1];
        norm += temp[0]*temp[0];
        if(norm < eps){
            barrier(*ctx);
            continue;
        }
        
        norm = sqrt(norm);
        for(int j = 0;j<=n-k;j++)
            temp[j]/=norm;

        len = n - k;
        base = len/m;
        if(tid < m) {
            begin = k + 1 + tid * base;
            end = k + (tid + 1) * base;
        }
        else {
            begin = k + 1 + m * base;
            end = n;
        }

        //printf("Я (%d) посчитал свои первые %d и %d!\n", tid, begin, end);
        //printf("%d нашел норму %e на %d-ой строчке \n", tid, norm, k);
        vector<double> scalars(n, 0);
        vector<double> scalars_r(n, 0);


        for(int i = k;i<=n;i++) 
            for(int j = begin;j<=end;j++) 
                scalars[j-begin] += temp[i - k] * a(i, j);


        for(int i = k;i<=n;i++) 
            for(int j = begin;j<=end;j++) 
                a(i, j) -= 2*temp[i- k] * scalars[j-begin];


        len = n;
        base = len/m;
        if(tid < m) {
            begin = 1 + tid * base;
            end = (tid + 1) * base;
        }
        else {
            begin = 1 + m * base;
            end = n;
        }
        for (int i = k; i <= n; ++i)
            for (int j = begin; j <= end; ++j)
                scalars_r[j - begin] += temp[i-k] * r(i, j);

        for (int i = k; i <= n; ++i)
            for (int j = begin; j <= end; ++j)
                r(i, j) -= 2 * temp[i-k] * scalars_r[j - begin];
        

        barrier(*ctx);
    }

    barrier(*ctx);

    base = (n-1) / m;
    if(tid < m) {
        begin = tid * base + 1;
        end = (tid + 1) * base;
    } 
    else {
        begin = m * base + 1;
        end = n - 1;
    }

    //printf("%d идет от %d до %d.\n", tid, begin, end);
    for(int i = begin;i<=end;i++) {
        
        for(int j = 1;j<=i-1;j++) 
            a(i,j) = 0;
        
        a(i, i) = 1;
        for(int j = i+1;j<=n;j++)
            a(i, j) /= norms[i-1];
        for(int j = 1;j<=n;j++)
            r(i, j) /= norms[i-1];
    }

    if(tid == 0) {
        for(int i = 1;i<=n-1;i++) 
            a(n,i) = 0;
        
        for(int j = 1;j<=n;j++)
            r(n, j) /= a(n, n);

        a(n, n) = 1;
    }

    barrier(*ctx);
    for(int k = n;k>=2;k--) {
        base = (k-1)/m;
        if(tid < m) {
            begin = tid * base + 1;
            end = (tid + 1) * base;
        } 
        else {
            begin = m * base + 1;
            end = k-1;
        }
        
        for(int i = begin;i<=end;i++) 
            for(int j =1;j<=n;j++) 
                r(i,j)-=a(i,k)*r(k,j);
            
        barrier(*ctx);
    }
    return NULL;
}


void treads_function_second(vector<double>& A, vector<double>& B, int n, int m) {
    if(m <= 0) 
        m = 1;

    B = unit_(n);

    int thread_count = (m == 1) ? 1 : (m + 1);

    GeneralContextSecond gc (A, B, n, m, thread_count);

    vector<pthread_t> threads (thread_count);
    vector<ContextSecond> ctxs;
    ctxs.reserve(thread_count);

    for(int k = 0;k<thread_count;k++) {
        ctxs.emplace_back(gc, k);
        pthread_create(&threads[k], NULL, worker_second, &ctxs[k]);
    }

    for(int k = 0;k<thread_count;k++) 
        pthread_join(threads[k], NULL);

    if(gc.failed)
        B = N;
}

