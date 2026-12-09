// Optimized ordinary CF: machine-word complete quotients, GMP denominator convergents.
#include <gmpxx.h>
#include <iostream>
#include <string>
#include <stdexcept>
#include <chrono>
using Z=mpz_class;
int main(int argc,char**argv){
    if(argc<2)return 2;
    Z D(argv[1]);
    if(D<2||mpz_perfect_square_p(D.get_mpz_t()))return 2;
    auto t0=std::chrono::steady_clock::now();
    Z a0;mpz_sqrt(a0.get_mpz_t(),D.get_mpz_t());
    Z q, qm1=0,qm2=1;
    unsigned long steps=0;
    if(mpz_fits_slong_p(D.get_mpz_t())&&D<Z(1000000000000000L)){
        const long n=D.get_si(),r=a0.get_si();
        long m=0,d=1,a=r;
        while(true){
            q=a*qm1+qm2;
            const long m1=d*a-m;
            const long d1=(n-m1*m1)/d;
            const long a1=(r+m1)/d1;
            m=m1;d=d1;a=a1;
            ++steps;
            if(d==1 && (steps&1)==0)break;
            qm2=std::move(qm1);qm1=std::move(q);
        }
    }else{
        Z m=0,d=1,a=a0;
        while(true){
            q=a*qm1+qm2;
            m=d*a-m;d=(D-m*m)/d;a=(a0+m)/d;
            ++steps;
            if(d==1 && (steps&1)==0)break;
            qm2=std::move(qm1);qm1=std::move(q);
        }
    }
    Z p2=D*q*q+1,p;
    mpz_sqrt(p.get_mpz_t(),p2.get_mpz_t());
    if(p*p!=p2)throw std::runtime_error("not square");
    auto t1=std::chrono::steady_clock::now();
    if(argc<3||std::string(argv[2])!="--quiet"){
        std::cout<<"D="<<D<<" x="<<q<<" y="<<p<<" steps="<<steps<<"\n";
        std::cerr<<"compute_us="<<std::chrono::duration_cast<std::chrono::microseconds>(t1-t0).count()<<"\n";
    }
}
