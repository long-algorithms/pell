// Auditable Conway/GMP Pell solver: sparse form transformation + modular unit order.
// This is a new reference implementation derived from the original algorithm,
// not a byte-for-byte modification of conway_full.cpp.
#include <gmpxx.h>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <chrono>

using Z=mpz_class;
using Factor=std::pair<Z,unsigned>;

static std::vector<Factor> factor(Z n) {
    if (n<1) throw std::invalid_argument("factor requires positive integer");
    std::vector<Factor> out;
    auto extract=[&](const Z& p) {
        unsigned e=0;
        while (mpz_divisible_p(n.get_mpz_t(),p.get_mpz_t())) {
            mpz_divexact(n.get_mpz_t(),n.get_mpz_t(),p.get_mpz_t()); ++e;
        }
        if (e) out.emplace_back(p,e);
    };
    extract(Z(2)); extract(Z(3));
    for (Z p=5, step=2; p*p<=n; p+=step, step=6-step) extract(p);
    if (n>1) out.emplace_back(n,1);
    return out;
}
static Z squarefree_part(const Z& n) {
    Z out=1;
    for (const auto& [p,e]:factor(n)) if(e&1) out*=p;
    return out;
}
struct Unit {
    Z x,y; // represents y+x*sqrt(D)
};
static Unit multiply(const Unit& a,const Unit& b,const Z& D) {
    return {a.x*b.y+a.y*b.x, a.y*b.y+D*a.x*b.x};
}
static Unit power(Unit a,Z n,const Z& D) {
    Unit r{0,1};
    while(n>0) {
        if(mpz_odd_p(n.get_mpz_t())) r=multiply(r,a,D);
        n>>=1;
        if(n>0) a=multiply(a,a,D);
    }
    return r;
}
static Unit multiply_mod(const Unit& a,const Unit& b,const Z& D,const Z& mod) {
    Unit r=multiply(a,b,D);
    r.x%=mod; r.y%=mod;
    return r;
}
static Unit power_mod(Unit a,Z n,const Z& D,const Z& mod) {
    a.x%=mod; a.y%=mod;
    Unit r{0,1};
    while(n>0) {
        if(mpz_odd_p(n.get_mpz_t())) r=multiply_mod(r,a,D,mod);
        n>>=1;
        if(n>0) a=multiply_mod(a,a,D,mod);
    }
    return r;
}
static bool divisible_at(const Unit& a,const Z& n,const Z& D,const Z& mod) {
    return power_mod(a,n,D,mod).x==0;
}
struct Solution { Unit base; Z exponent; Z squarefree; unsigned long steps; };

// Complete a reduced-form walk once its final form has c in {1,-1,2,-2,4,-4}.
// The formulas are norm-preserving compositions; the norm check is independent.
// Minimality follows from the quadratic-form reduction theorem, not this check.
static Unit finish_squarefree(const Z& D, const Z& x0, const Z& y0, const Z& c) {
    Z x=x0, y=y0;
    if (c==-1) {
        x=2*x0*y0;
        y=y0*y0+D*x0*x0;
    } else if (c==2 || c==-2) {
        x=x0*y0;
        y=(y0*y0+D*x0*x0)/2;
    } else if (c==4) {
        if (mpz_even_p(y0.get_mpz_t())) {
            x=x0*y0/2;
            y=(y0*y0-2)/2;
        } else {
            x=x0*(y0*y0-1)/2;
            y=y0*(y0*y0-3)/2;
        }
    } else if (c==-4) {
        x=x0*y0*(y0*y0+1)*(y0*y0+3)/2;
        y=(y0*y0+2)*((y0*y0+1)*(y0*y0+3)/2-1);
    } else if (c!=1) {
        throw std::runtime_error("unsupported terminal form");
    }
    if (x<0) x=-x;
    if (y<0) y=-y;
    if (y*y-D*x*x!=1)
        throw std::runtime_error("Conway shortcut failed to produce norm +1");
    return {x,y};
}

static std::pair<Unit,unsigned long> conway_squarefree(const Z& D,bool shortcut=true) {
    if(D<2 || mpz_perfect_square_p(D.get_mpz_t())) throw std::invalid_argument("D must be a positive nonsquare");
    Z root; mpz_sqrt(root.get_mpz_t(),D.get_mpz_t());
    Z m; Z m_arg=D+2; mpz_sqrt(m.get_mpz_t(),m_arg.get_mpz_t());
    Z a=1,b=2*m,c=m*m-D;
    Z delta=(b+2*root)/(2*c); // signed truncation: same in original since numerator >= 0
    // Sparse accumulator M: applying T_delta multiplies M on the right.
    Z p11=0,p12=1,p21=-1,p22=-delta;
    unsigned long steps=0;
    auto done=[&]() {return c==1 || (shortcut && (c==-1 || c==2 || c==-2 || c==4 || c==-4));};
    while(!done()) {
        Z t=c*delta;
        Z aa=c, bb=2*t-b, cc=a+delta*(t-b);
        a=std::move(aa); b=std::move(bb); c=std::move(cc);
        delta=(b+2*root)/(2*c);
        Z new11=p12, new12=delta*p12-p11;
        Z new21=p22, new22=delta*p22-p21;
        p11=std::move(new11); p12=std::move(new12);
        p21=std::move(new21); p22=std::move(new22);
        ++steps;
        if (steps > 100000000UL) throw std::runtime_error("nontermination");
    }
    Unit u=finish_squarefree(D,p21,p11+m*p21,c);
    return {u,steps};
}

// Fast form arithmetic for moderately sized D. GMP is still used for
// the ever-growing unimodular transformation. __int128 guards intermediates.
static std::pair<Unit,unsigned long> conway_squarefree_small(const Z& D, bool shortcut=true) {
    const long long n=D.get_si();
    const auto sqrt_ll=[](long long a)->long long {
        Z t=static_cast<long>(a),r; mpz_sqrt(r.get_mpz_t(),t.get_mpz_t());return r.get_si();
    };
    const long long root=sqrt_ll(n), m=sqrt_ll(n+2);
    long long a=1,b=2*m,c=m*m-n;
    long long delta=(b+2*root)/(2*c);
    Z p11=0,p12=1,p21=-1,p22=-static_cast<long>(delta);
    unsigned long steps=0;
    auto done=[&]() {return c==1 || (shortcut && (c==-1 || c==2 || c==-2 || c==4 || c==-4));};
    auto safe_cast=[](__int128 t)->long long {
        if(t>INT64_MAX || t<INT64_MIN) throw std::overflow_error("form coefficient overflow");
        return (long long)t;
    };
    while(!done()) {
        auto t=(__int128)c*delta;
        auto aa=c, bb=safe_cast(2*t-b), cc=safe_cast((__int128)a+delta*(t-b));
        a=aa;b=bb;c=cc;
        if(c==0)throw std::runtime_error("zero form coefficient");
        delta=safe_cast(((__int128)b+2*root)/(2*(__int128)c));
        Z new11=p12, new12=static_cast<long>(delta)*p12-p11;
        Z new21=p22, new22=static_cast<long>(delta)*p22-p21;
        p11=std::move(new11);p12=std::move(new12);
        p21=std::move(new21);p22=std::move(new22);
        ++steps;
        if(steps>100000000UL)throw std::runtime_error("nontermination");
    }
    Unit u=finish_squarefree(D,p21,p11+Z(static_cast<long>(m))*p21,Z(static_cast<long>(c)));
    return {u,steps};
}
static Z order_prime_power(const Unit& u,const Z& d,const Z& p,unsigned e) {
    Z r;
    if (p==2) r=2;
    else if (mpz_divisible_p(d.get_mpz_t(),p.get_mpz_t())) r=p;
    else r=(p-mpz_jacobi(d.get_mpz_t(),p.get_mpz_t()))/2;
    // Find smallest r among divisors of the known modulus-p bound.
    for(const auto& [q,f]:factor(r)) {
        for(unsigned j=0;j<f;++j) {
            Z candidate=r/q;
            if(divisible_at(u,candidate,d,p)) r=candidate;
            else break;
        }
    }
    // Each prime-power lift either keeps the order or multiplies it by p.
    Z modulus=p;
    for(unsigned i=1;i<e;++i) {
        modulus*=p;
        if(!divisible_at(u,r,d,modulus)) r*=p;
    }
    if(!divisible_at(u,r,d,modulus)) throw std::runtime_error("order lifting failed");
    return r;
}
static Solution solve(const Z& D,bool shortcut=true,bool force_gmp=false) {
    if(D<2 || mpz_perfect_square_p(D.get_mpz_t())) throw std::invalid_argument("D must be a positive nonsquare");
    // Shortcut formulas are implemented for the squarefree parameter d.
    Z d=squarefree_part(D);
    auto [base,steps]=(!force_gmp && mpz_fits_slong_p(d.get_mpz_t()) && d < Z(1000000000000000L)) ? conway_squarefree_small(d,shortcut) : conway_squarefree(d,shortcut);
    Z s; Z sqpart=D/d; mpz_sqrt(s.get_mpz_t(),sqpart.get_mpz_t());
    Z exponent=1;
    for(const auto& [p,e]:factor(s)) {
        Z q=order_prime_power(base,d,p,e);
        mpz_lcm(exponent.get_mpz_t(),exponent.get_mpz_t(),q.get_mpz_t());
    }
    return {base,exponent,d,steps};
}
int main(int argc,char**argv) {
    try {
        if(argc<2) {std::cerr<<"Usage: solver D [--expand] [--no-shortcut] [--quiet] [--force-gmp]\n"; return 2;}
        Z D(argv[1]); bool expand=false, shortcut=true, quiet=false, force_gmp=false;
        for(int i=2;i<argc;i++) {std::string opt=argv[i];
            if(opt=="--expand") expand=true;
            else if(opt=="--no-shortcut") shortcut=false;
            else if(opt=="--quiet") quiet=true;
            else if(opt=="--force-gmp") force_gmp=true;
            else throw std::invalid_argument("unknown option "+opt);
        }
        auto t0=std::chrono::steady_clock::now();
        auto r=solve(D,shortcut,force_gmp);
        auto t1=std::chrono::steady_clock::now();
        Z expanded_x;
        Unit expanded_unit;
        if(expand) {
            if(r.exponent==1 && r.squarefree==D) {
                // Already the fully expanded fundamental unit; do not check its norm twice.
                expanded_unit=r.base;
                expanded_x=r.base.x;
            } else {
                expanded_unit=power(r.base,r.exponent,r.squarefree);
                Z ratio=D/r.squarefree, scale;
                mpz_sqrt(scale.get_mpz_t(),ratio.get_mpz_t());
                if(!mpz_divisible_p(expanded_unit.x.get_mpz_t(),scale.get_mpz_t()))
                    throw std::runtime_error("nonintegral lifted solution");
                expanded_x=expanded_unit.x/scale;
                if(expanded_unit.y*expanded_unit.y-D*expanded_x*expanded_x!=1)
                    throw std::runtime_error("expanded output has wrong norm");
            }
        }
        auto t2=std::chrono::steady_clock::now();
        if(!quiet) {
            std::cout<<"D="<<D<<" squarefree="<<r.squarefree<<" steps="<<r.steps<<" exponent="<<r.exponent<<"\n";
            std::cout<<"base_x="<<r.base.x<<" base_y="<<r.base.y<<"\n";
        }
        if(expand && !quiet) std::cout<<"x="<<expanded_x<<" y="<<expanded_unit.y<<"\n";
        if(!quiet) std::cerr<<"compute_us="<<std::chrono::duration_cast<std::chrono::microseconds>(t1-t0).count()
                            <<" expand_us="<<std::chrono::duration_cast<std::chrono::microseconds>(t2-t1).count()<<"\n";
    }catch(const std::exception& e){std::cerr<<"error: "<<e.what()<<"\n"; return 1;}
}
