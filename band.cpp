// Exact search for triple inverse images of sigma_3 in [lo^3, hi^3).
// GCC or Clang, C++17. The digest is only a necessary filter.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using U=uint64_t;
using W=__uint128_t;
W cube(U x){return W(x)*x*x;}
std::string decimal(W x){std::string s;do{s+=char('0'+x%10);x/=10;}while(x);std::reverse(s.begin(),s.end());return s;}
U floor_root(W x){
 U n=static_cast<U>(std::cbrt(static_cast<long double>(x)));
 while(cube(n+1)<=x)++n;
 while(cube(n)>x)--n;
 return n;
}
U mix(U x){x^=x>>30;x*=0xbf58476d1ce4e5b9ULL;x^=x>>27;x*=0x94d049bb133111ebULL;return x^(x>>31);}
U digest(W x){return mix(U(x)^mix(U(x>>64)));}
struct Prime {unsigned p,one,five;};
std::vector<Prime> primes_to(U limit){
 std::vector<Prime> out;
 std::vector<bool> composite(limit+1);
 for(unsigned p=2;p<=limit;p++)if(!composite[p]){
   for(U j=U(p)*p;j<=limit;j+=p)composite[j]=true;
   if(p>=5){unsigned inverse=(p%6==1?(5*p+1):(p+1))/6;
    out.push_back({p,p-inverse,(p-(5*inverse)%p)%p});}
 }
 return out;
}
// Write x=b*u with b supported on 2,3 and gcd(u,6)=1. For u>0,
// 1 <= sigma_3(u)/u^3 < 203/200, by summing reciprocal cubes.
template<typename Visit> void enumerate(U lo,U hi,const std::vector<Prime>&primes,Visit visit){
 W begin=cube(lo),end=cube(hi);
 const size_t block=32768;
 std::vector<U> rest(block);std::vector<W> small(block);
 for(U two=1;two<hi;two*=2){
  W s2=(8*cube(two)-1)/7;
  for(U b=two;b<hi;b*=3){
   U three=b/two; W sb=s2*((27*cube(three)-1)/26);
   U high=floor_root((end-1)/sb);
   W denominator=203*sb,numerator=200*begin;
   U low=numerator?floor_root((numerator-1)/denominator)+1:1;
   if(high<low)continue;
   for(unsigned r:{1U,5U}){
    U jstart=low<=r?0:(low-r+5)/6;
    if(high<r)continue;
    U jend=(high-r)/6+1;
    for(U j0=jstart;j0<jend;j0+=block){
     unsigned size=unsigned(std::min<U>(block,jend-j0));
     U max_u=6*(j0+size-1)+r;
     for(unsigned i=0;i<size;i++){rest[i]=6*(j0+i)+r;small[i]=1;}
     for(auto pp:primes){
      unsigned p=pp.p;if(U(p)*p>max_u)break;
      unsigned residue=r==1?pp.one:pp.five;
      unsigned delta=unsigned((residue+p-j0%p)%p);
      if(delta>=size)continue;
      W p3=cube(p);
      for(unsigned i=delta;i<size;i+=p){
       rest[i]/=p; W s=1+p3;
       while(rest[i]%p==0){rest[i]/=p;s=1+p3*s;}
       small[i]*=s;
      }
     }
     for(unsigned i=0;i<size;i++){
      W value=small[i]*sb;
      if(rest[i]>1)value*=1+cube(rest[i]);
      if(begin<=value && value<end)visit(b*(6*(j0+i)+r),value);
     }
    }
   }
  }
 }
}
int main(int argc,char**argv){
 if(argc!=3){std::cerr<<"usage: band lower-root upper-root\n";return 2;}
 U lo=std::stoull(argv[1]),hi=std::stoull(argv[2]);
 if(lo>=hi||hi>60000000000ULL)return 2;
 auto primes=primes_to(U(std::sqrt((long double)hi))+2);
 std::array<std::vector<U>,4096> batches;
 for(auto &v:batches)v.reserve((hi-lo)/batches.size()*106/100+32);
 U count=0,distinct_pairs=0;std::vector<U> suspect;
 enumerate(lo,hi,primes,[&](U,W y){U h=digest(y);batches[h%4096].push_back(h);++count;});
 for(auto &vals:batches){
  std::sort(vals.begin(),vals.end());
  for(size_t i=0,j;i<vals.size();i=j){j=i+1;while(j<vals.size()&&vals[j]==vals[i])j++;
   if(j-i>=2)distinct_pairs++;
   if(j-i>=3)suspect.push_back(vals[i]);
  }
  std::vector<U>().swap(vals);
 }
 std::sort(suspect.begin(),suspect.end());
 std::map<W,std::vector<U>> actual;
 if(!suspect.empty())enumerate(lo,hi,primes,[&](U n,W y){if(std::binary_search(suspect.begin(),suspect.end(),digest(y)))actual[y].push_back(n);});
 U triple=0;
 for(auto &[y,v]:actual)if(v.size()>=3){triple++;std::sort(v.begin(),v.end());std::cout<<"group "<<decimal(y);for(U n:v)std::cout<<" "<<n;std::cout<<"\n";}
 std::cout<<"band "<<lo<<" "<<hi<<" counted "<<count<<" pair_keys "<<distinct_pairs<<" candidate_keys "<<suspect.size()<<" triple_groups "<<triple<<"\n";
}

