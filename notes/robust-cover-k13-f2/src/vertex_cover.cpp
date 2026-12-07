// Exact cyclic covers robust to f unavailable sites, including even periods.
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
struct Search{
 int v,k,f,budget,limit;
 vector<bool> marked;
 vector<int> sites,r,tau;
 unsigned long long nodes=0;string dest;
 chrono::steady_clock::time_point start=chrono::steady_clock::now();
 int wrap(int x)const{return (x+v)%v;}
 int penalty(int d)const{return r[d]-min(tau[d],f+1);}
 int advance(int x,int d){
  if(2*d==v)return 1;
  int order=v/gcd(v,d),a=0,b=0,y=wrap(x+d);
  while(marked[y]){a++;y=wrap(y+d);}
  if(a==order-1)return (order+1)/2-(order-1)/2;
  y=wrap(x-d);while(marked[y]){b++;y=wrap(y-d);}
  return (a+1+b)/2-a/2-b/2;
 }
 bool visit(int lo,int excess){
  if((++nodes%32768)==0&&limit&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>=limit)throw 1;
  if(sites.size()==(size_t)k){
   if(*min_element(tau.begin()+1,tau.end())<f+1)return false;
   ofstream w(dest);for(int x:sites)w<<x<<' ';w<<'\n';return true;
  }
  for(int x=lo;x<=v-(k-(int)sites.size());++x){
   vector<pair<int,int>> add;vector<int> degree(v/2+1);
   for(int y:sites){int dist=abs(x-y),d=min(dist,v-dist);if(!degree[d]++)add.push_back({d,0});}
   int new_excess=excess;
   for(auto &[d,dt]:add){dt=advance(x,d);new_excess-=penalty(d);r[d]+=degree[d];tau[d]+=dt;new_excess+=penalty(d);}
   if(new_excess<=budget){
    marked[x]=true;sites.push_back(x);
    if(visit(x+1,new_excess))return true;
    sites.pop_back();marked[x]=false;
   }
   for(auto [d,dt]:add){tau[d]-=dt;r[d]-=degree[d];}
  }
  return false;
 }
};
int main(int argc,char**argv){
 if(argc<6)return 1;
 Search a;a.v=stoi(argv[1]);a.k=stoi(argv[2]);a.f=stoi(argv[3]);a.limit=stoi(argv[4]);a.dest=argv[5];
 if(a.k>a.v||a.v<3||a.f>=a.k)return 1;
 a.budget=a.k*(a.k-1)/2-(a.f+1)*(a.v/2);
 a.r.resize(a.v/2+1);a.tau.resize(a.v/2+1);a.marked.resize(a.v);
 bool analytically_impossible=a.budget<0;
 if(a.v%2&&a.f%2&&a.k%2==0&&2*(a.f+2)*a.budget<a.k)analytically_impossible=true;
 if(a.v%2&&a.budget==0&&a.f*a.k*(a.k-1)/2%4)analytically_impossible=true;
 if(analytically_impossible){cout<<"counting exclusion\n";return 0;}
 a.sites={0,1};a.r[1]=a.tau[1]=1;a.marked[0]=a.marked[1]=true;
 try{if(a.visit(2,0))cout<<"witness";else cout<<"exclusion";}
 catch(int){cout<<"unfinished";}
 cout<<" n "<<a.v<<" k "<<a.k<<" f "<<a.f<<" nodes "<<a.nodes<<endl;
}
