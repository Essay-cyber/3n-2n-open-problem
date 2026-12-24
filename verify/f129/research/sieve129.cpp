#include <string>
// Pure integer certificate, C++17. See README for build and replay.
#include <algorithm>
#include <array>
#include <vector>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <cstdint>
#include <atomic>
#include <thread>
#ifdef _MSC_VER
#include <intrin.h>
#endif
using namespace std;
using I=uint64_t;
void check(bool b){if(!b)throw runtime_error("integer certificate failed");}
constexpr I S=I(1)<<48,L=I(1)<<16,unit=I(1)<<20,top=I(1)<<32,cut=I(1)<<25,step=64,seg=1<<19;
inline I mulshift(I a,I b,int s){
#ifdef _MSC_VER
 I high=0,low=_umul128(a,b,&high);
 return (low>>s)|(high<<(64-s));
#else
 return I((__uint128_t(a)*b)>>s);
#endif
}
inline int lg(I p){
#ifdef _MSC_VER
 unsigned long x;_BitScanReverse64(&x,p);return int(x);
#else
 return 63-__builtin_clzll(p);
#endif
}
I series(I m){
 // 2*atanh((m-2^16)/(m+2^16)); every division rounds down.
 I t=((m-L)<<44)/(m+L),z=t,s=0;
 for(int i=1;i<=21;i+=2){s+=2*z/i;z=mulshift(mulshift(z,t,44),t,44);}
 return s>>24;
}
vector<I> small(cut/2+1),big(top/step+1),table(L);
I l2;
inline I weight(I p){
 int e=lg(p);I k=e>=16?p>>(e-16):p<<(16-e);
 return e*l2+table[k-L];
}
void sieve(){
 for(I j=0;j<L;j++)table[j]=series(L+j);
 l2=series(2*L);
 vector<pair<I,I>> powers;
 vector<int> primes;
 vector<unsigned char> mask(65537);
 for(I p=2;p*p<=top;p++)if(!mask[p]){
  for(I v=p*p;v<=top;){powers.emplace_back(v,weight(p));if(v>top/p)break;v*=p;}
  for(I i=p*p;i<=65536;i+=p)mask[i]=1;
  if(p>2)primes.push_back(p);
 }
 sort(powers.begin(),powers.end());
 vector<unsigned char> a(seg/2);
 I count=0,total=0,pos=0;
 for(I b=0;b<top;b+=seg){
  fill(a.begin(),a.end(),0);
  if(b==0)a[0]=1;
  for(I p:primes){
   if(p*p>=b+seg)break;
   I t=max(p*p,((b+p-1)/p)*p);if(!(t&1))t+=p;
   for(I j=(t-b)/2;j<seg/2;j+=p)a[j]=1;
  }
  for(I j=0;j<seg/2;j++){
   I x=b+2*j+2;
   if(!a[j]){total+=weight(x-1);count++;}
   if(x==2){total+=l2;count++;}
   while(pos<powers.size()&&powers[pos].first<=x)total+=powers[pos++].second;
   if(x<=cut)small[x/2]=total;
   if(!(x%step))big[x/step]=total;
  }
 }
 check(pos==powers.size()&&count==203280221);
 for(I j=0;j<=cut;j+=step)check(big[j/step]==small[j/2]);
 cout<<"sieve "<<top<<" primes "<<count<<" powers "<<pos<<" lower "<<total<<endl;
}
struct Row{I l,u,d,e;};
struct Ans{I a=0,b=0,parts=0,tries=0,maxdiv=0,worst=~I(0),where=0,failed=0;};
inline I below(I x){return x<=cut?small[x/2]:big[x/step];}
inline I above(I x){return x<=cut?small[(x+1)/2]:big[(x+step-1)/step];}
I root(I a){I l=0,h=I(1)<<25;while(h-l>1){I m=(l+h)/2;if(m*m<=a)l=m;else h=m;}return l;}
void run(Ans& r,I g,const vector<Row>& v,I init){
 I z=0,R=0,D=0,a=r.a,div=init;
 while(a<r.b){
  while(z<v.size()&&mulshift(v[z].u,a,48)>top){
   const auto&t=v[z++];R+=t.u-t.l-t.e;D+=t.d;
  }
  I h=root(a),loss=(D+h-1)/h;
  check(R>=loss&&R<S);
  I an=R-loss;
  I b=min(r.b,a+max(I(1),a/div)),sum=0;
  for(I j=z;j<v.size();j++){
   const auto& t=v[j];
   I l=mulshift(t.l,b,48),u=mulshift(t.u,a,48);
   if(u>l){
    I hi=below(u),lo=above(l);
    if(hi>lo)sum+=hi-lo;
   }
  }
  // sum in 2^20 units, g and an in 2^48 units. b<2^44.
  I lhs=sum+mulshift(an,a,28),rhs=mulshift(g,b,28)+1;
  r.tries++;
  if(lhs<=rhs){
   if(div>=(1<<24)){r.failed=a;r.worst=rhs-lhs;return;}
   div*=2;continue;
  }
  I slack=lhs-rhs;
  if(slack<r.worst){r.worst=slack;r.where=a;}
  r.maxdiv=max(r.maxdiv,div);r.parts++;a=b;
  if(slack>35*a&&div>32768)div/=2;
 }
}
int main(int argc,char**argv){
 check(argc==2||argc==3);I init=argc==3?stoull(argv[2]):131072;
 ifstream file(argv[1]);I a,g,n,stop;file>>a>>g>>n>>stop;
 check(file&&a>=100000000&&stop>a&&stop<(I(1)<<44)&&g<S&&n>0&&n<20000);
 vector<Row> v(n);I R=0,D=0,last=S;
 for(auto& t:v){
  file>>t.l>>t.u>>t.d>>t.e;
  check(file&&t.u<=last&&t.u>t.l+t.e&&t.l>0&&t.e<S/1000&&t.d<2*S);
  R+=t.u-t.l-t.e;D+=t.d;last=t.l;
 }
 check(R<S&&R>g&&D/root(stop)<R-g);
 sieve();
 vector<Ans> ranges;
 while(a<stop){I b=min(stop,a+a/2);ranges.push_back({a,b});a=b;}
 atomic<int> next(0);vector<thread> workers;
 for(int i=0;i<4;i++)workers.emplace_back([&](){
  for(;;){int j=next.fetch_add(1);if(j>=int(ranges.size()))return;run(ranges[j],g,v,init);}
 });
 for(auto& t:workers)t.join();
 I f=0,total=0;
 for(auto& r:ranges){
  cout<<r.a<<" "<<r.b<<" parts "<<r.parts<<" tries "<<r.tries<<" maxdiv "<<r.maxdiv
      <<" minimum units "<<r.worst<<" at "<<r.where<<" failed "<<r.failed<<endl;
  total+=r.parts;f+=bool(r.failed);
 }
 if(f)return 2;
 cout<<"infinite from "<<stop<<" analytic floor "<<R-(D+root(stop)-1)/root(stop)<<" target "<<g<<endl;
 cout<<"PASS "<<total<<" blocks"<<endl;
}
