// Exact construction for Section 6 of Waring_Anchor_Root_20261231.md.
// g++ -std=c++17 -O2 Waring_Anchor_Root_Large.cpp -lgmpxx -lgmp -o anchor_large
// ./anchor_large
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <stdexcept>
using Z = mpz_class;
static void check(bool ok, const char* msg) {
    if (!ok) throw std::runtime_error(msg);
}
static Z p3(unsigned long j) {
    Z r;
    mpz_ui_pow_ui(r.get_mpz_t(), 3, j);
    return r;
}
static unsigned long bits(const Z& a) { return mpz_sizeinbase(a.get_mpz_t(), 2); }
static Z ceildiv(const Z& a, const Z& b) {
    Z q;
    mpz_cdiv_q(q.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
    return q;
}
int main() {
    constexpr unsigned long m=20000000, k=40, n=m+k;
    // The companion Python checker verifies the floor defining ell0 by log intervals.
    constexpr unsigned long ell0=2862952;
    const Z A=Z(1)<<m, D=Z(1)<<n, d=p3(k), B=p3(m), H=B*d;
    const Z V=(B>>m)+1, Em=(V<<m)-B;
    Z W=(((V-1)*d)>>k)+1;
    if (W%3==0) ++W;
    const Z a=d*V-(W<<k);
    check(a>0 && a<d && a%3!=0 && W%3!=0, "primitive direction");
    std::array<Z,3> q;
    Z M=p3(m/100)<<(m/20);
    for (int i=0;i<3;i++) {
        auto l=ell0-i;
        q[i]=(p3(l)>>l)+1;
        M*=q[i]*(q[i]+1);
    }
    check((M<<(m+k+4))<=B,"modulus size");
    const Z step=2*d*M, base=(W<<n)-H, low=(H>>(n+1))+1;
    Z E=base+ceildiv(low-base,step)*step;
    if (E==base) E+=step;
    const Z T=(W<<n)-E;
    check((E<<(n+1))>=H && (E<<(n+2))<=3*H, "error interval");
    check(T>0 && T!=H && (T-H)%step==0, "different numerator");
    check(E>0 && E<D && (E<<n)<T && (T>>n)+1==W,"synthetic failure");
    const Z Tm=T/d, Emp=(V<<m)-Tm;
    check(Tm*d==T && Emp>0 && Emp<A && Emp%2==1, "dyadic anchor");
    check(Emp!=Em && (Emp-Em)%(2*M)==0, "joint congruence");
    check(d*Emp==(a<<m)+E, "transfer identity");
    for (int i=0;i<3;i++) {
        unsigned long l=ell0-i;
        const Z den=p3(m-l)<<l;
        check((q[i]-1)*den<Tm && Tm<=q[i]*den,"preserved ceiling");
        check((Emp-Em)%q[i]==0 && (Emp-Em)%(q[i]+1)==0, "adjacent pair");
    }
    std::cout<<"m="<<m<<" k="<<k<<" n="<<n<<"\n";
    std::cout<<"ell="<<ell0<<","<<ell0-1<<","<<ell0-2<<"\n";
    std::cout<<"t="<<a<<"/"<<d<<"\n";
    std::cout<<"bits(M)="<<bits(M)<<" bits(E')="<<bits(E)
             <<" bits(T)="<<bits(T)<<"\n";
    std::cout<<"PASS: synthetic sample only. No large polynomial was computed.\n";
}
