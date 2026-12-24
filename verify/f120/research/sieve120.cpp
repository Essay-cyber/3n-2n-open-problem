// Integer lower sums for psi, followed by an infinite-range analytic bound.
// g++ -std=c++17 -O3 sieve120.cpp -o sieve120 && ./sieve120 bands120.txt
#include <vector>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <cstdint>
#include <stdexcept>
using namespace std;
using I=int64_t; using Z=__int128_t;
void req(bool ok){if(!ok)throw logic_error("certificate failed");}
constexpr I L=1<<16, S=I(1)<<48, T=I(1)<<24, top=I(1)<<31, cut=1<<26, stride=32, seg=1<<19;
I weight(I i){
    const Z h=Z(1)<<50,t=Z(i-L)*h/(i+L);
    Z s=0,v=t;
    for(I j=1;j<=21;j+=2){s+=2*v/j;v=v*t/h*t/h;}
    return I(s*T/h);
}
vector<I> A(cut/2+1),B(top/stride+1),tab(L);
I logp(I p){
    I e=63-__builtin_clzll(p),idx=e<16?p<<(16-e):p>>(e-16);
    return weight(2*L)*e+tab[idx-L];
}
void sieve(){
    for(I j=0;j<L;j++)tab[j]=weight(L+j);
    const I l2=weight(2*L);
    vector<int> small(50000);vector<uint8_t>sieve(seg/2);vector<I> primes;
    vector<pair<I,I>> pp;
    for(I p=2;p*p<=top;p++)if(!small[p]){
        for(I q=p*p;q<=top;){
            pp.emplace_back(q,logp(p));if(q>top/p)break;q*=p;
        }
        for(I j=p*p;j<50000;j+=p)small[j]=1;
        if(p>2)primes.push_back(p);
    }
    sort(pp.begin(),pp.end());size_t idx=0;
    I cnt=0,total=0;
    for(I a=0;a<top;a+=seg){
        fill(sieve.begin(),sieve.end(),0);
        if(!a)sieve[0]=1;
        for(I p:primes){
            if(p*p>=a+seg)break;
            I v=max(p*p,((a+p-1)/p)*p);if(!(v%2))v+=p;
            for(I i=(v-a)/2;i<seg/2;i+=p)sieve[i]=1;
        }
        for(I i=0;i<seg/2;i++){
            I x=a+2*i+2;
            if(!sieve[i]){
                I p=x-1,e=63-__builtin_clzll(p),j=e<16?p<<(16-e):p>>(e-16);
                total+=e*l2+tab[j-L];cnt++;
            }
            if(x==2){total+=l2;cnt++;}
            while(idx<pp.size() && pp[idx].first<=x){total+=pp[idx].second;idx++;}
            if(x<=cut)A[x/2]=total;
            if(x%stride==0)B[x/stride]=total;
        }
    }
    for(I i=0;i<=cut/stride;i++)req(A[i*(stride/2)]==B[i]);
    req(idx==pp.size() && cnt==105097565 && pp.size()==5136);
    cout<<"sieve "<<top<<" primes "<<cnt<<" higher "<<idx<<" lower sum "<<total<<endl;
}
inline I below(I x){return x<=cut?A[x/2]:B[x/stride];}
inline I above(I x){return x<=cut?A[(x+1)/2]:B[(x+stride-1)/stride];}
struct Band{I l,u,d,e;};
I root(I a){I l=0,h=1<<25;while(h-l>1){I m=(l+h)/2;if(m*m<=a)l=m;else h=m;}return l;}
void test(I start,I goal,const vector<Band>& band){
    I n=band.size(),z=0,R=0,D=0,a=start,parts=0,div=32768,worst=INT64_MAX,wpos=0,tries=0,maxdiv=0;
    req(n>0 && n<20000 && 0<goal && goal<S && a>100000000);
    while(a<(I(1)<<48)){
        while(z<n && (Z(band[z].u)*a>>48)>top){
            R+=band[z].u-band[z].l-band[z].e;
            D+=band[z].d;z++;
        }
        req(D>=0 && R>=0 && R<S); I r=root(a);req(r*r<=a && (r+1)*(r+1)>a);
        I analytic=R-(D+r-1)/r;
        if(z==n){
            req(analytic>goal);
            cout<<"blocks "<<parts<<" trials "<<tries<<" maxdiv "<<maxdiv<<" minimum slack x1e12 "<<worst<<" at "<<wpos<<endl;
            cout<<"infinite from W="<<a<<" margin x2^48 "<<analytic-goal<<endl;
            return;
        }
        I b=a+max(I(1),a/div);I sum=0;
        for(I k=z;k<n;k++){
            const Band& t=band[k];
            I l=Z(t.l)*b>>48,u=Z(t.u)*a>>48;
            if(u>l)sum+=max(I(0),below(u)-above(l));
        }
        tries++;
        Z margin=(Z(sum)<<24)+Z(analytic)*a-Z(goal)*b;
        if(margin<=0){
            if(div>=(1<<23)){cout<<"failed at "<<a<<" slack x1e12 "<<I((margin/a)*1000000000000LL/S)<<endl;req(false);}
            div*=2;continue;
        }
        req(margin<(Z(1)<<86)); I slack=I(margin*1000000000000LL/(Z(S)*b));
        if(slack<worst){worst=slack;wpos=a;}
        maxdiv=max(maxdiv,div);a=b;parts++;
        if(slack>50000000 && div>16384)div/=2;
    }
    req(false);
}
int main(int argc,char**argv){
    req(argc==2);ifstream f(argv[1]);req(bool(f));
    sieve();
    I w,g,n,cases=0;
    while(f>>w>>g>>n){
        req(n>0 && n<20000);vector<Band> q(n);I last=S;
        for(auto& t:q){
            f>>t.l>>t.u>>t.d>>t.e;
            req(f && t.u<=last && t.u>t.l && t.l>0 && t.d<=2*S && t.d>=0 && t.e>0 && t.e<S/1000);
            last=t.l;
        }
        cout<<"W0 "<<w<<" goal x2^48 "<<g<<" bands "<<n<<endl;
        test(w,g,q);cases++;
    }
    req(f.eof() && cases==2);
    cout<<"SIEVE PASS "<<cases<<endl;
}
