// F114 integer lower certificate for 44739275 <= M < 300000000.
// g++ -std=c++17 -O3 finite114.cpp -o finite114 && ./finite114
#include <cstdint>
#include <algorithm>
#include <vector>
#include <array>
#include <iostream>
#include <fstream>
#include <stdexcept>
using namespace std;
using I=int64_t;
using Z=__int128_t;
void req(bool b){if(!b)throw logic_error("F114");}
constexpr I L=1<<16,G=1<<20,top=600000000,seglen=1<<19,F=1<<24,R=64;
constexpr I goal=1779700,cut=top/2,low=44739275,scale=G/4;
I weight(I i){
    const Z h=Z(1)<<50,t=Z(i-L)*h/(i+L);
    Z s=0,v=t;
    for(I j=1;j<=21;j+=2){s+=2*v/j;v=v*t/h*t/h;}
    return I(s*G/h);
}
int main(){
    vector<array<I,4>> bands;
    ifstream file("bands114.txt");
    for(I a,b,c,d;file>>a>>b>>c>>d;){
        req(0<a && 0<c && max(a,c)<1000000 && min(b,d)>0 && max(b,d)<1000000);
        req(a*d<b*c && c<=2*d);
        bands.push_back({a,b,c,d});
    }
    req(file.eof() && bands.size()==190);
    vector<I>P(top/R+1),S(F/2+1),table(L);
    for(I j=0;j<L;j++)table[j]=weight(L+j);
    I l2=weight(2*L);
    vector<uint8_t>small(25000),seg(seglen);
    for(I p=2;p*p<25000;p++)if(!small[p])
        for(I i=p*p;i<25000;i+=p)small[i]=1;
    I count=0,s=0;
    for(I a=0;a<top;a+=seglen){
        fill(seg.begin(),seg.end(),0);
        for(I p=3;p<25000;p+=2)if(!small[p]){
            I v=max(p*p,((a+p-1)/p)*p);
            if(!(v%2))v+=p;
            for(I i=v-a;i<seglen;i+=2*p)seg[i]=1;
        }
        for(I i=0;i<seglen && a+i<top;i+=2){
            I x=a+i;
            if(x==2){s+=l2;count++;}
            if(x%R==0)P[x/R]=s/scale;
            if(x<F)S[x/2]=s/scale;
            if(!x||seg[i+1])continue;
            I p=x+1,e=63-__builtin_clzll(p),idx=e<16?p<<(16-e):p>>(e-16);
            req(idx>=L&&idx<2*L);
            s+=l2*e+table[idx-L];count++;
        }
    }
    req(s<(I(1)<<50));
    S[F/2]=P[F/R];P[top/R]=s/scale;
    for(I i=0;i<=F/R;i++)req(P[i]==S[i*(R/2)]);
    cout<<"sieve "<<top<<" "<<count<<" "<<s<<"\n";
    auto above=[&](I x){return x<=F?S[(x+1)/2]:P[(x+R-1)/R];};
    auto below=[&](I x){return x<=F?S[x/2]:P[x/R];};
    I worst=INT64_MAX,start=0,bins=0;
    for(I lo=low;lo<cut;){
        I hi=min(cut-1,lo+lo/65536),sum=0;
        for(auto [a,b,c,d]:bands){
            I l=a*hi/b,u=c*lo/d-4;
            req(l>=0&&u<top);
            if(u>l)sum+=max(I(0),below(u)-above(l)-1);
        }
        req(sum>=0&&sum<(I(1)<<33));
        I gap=sum*1000000-4*goal*hi;
        if(gap<worst){worst=gap;start=lo;}
        bins++;lo=hi+1;
    }
    cout<<"bands "<<bands.size()<<" bins "<<bins<<" target "<<goal<<" min integer margin "<<worst<<" at "<<start<<"\n";
    req(worst>0);
    cout<<"F114 FINITE PASS\n";
}
