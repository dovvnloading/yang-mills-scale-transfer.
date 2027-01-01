// Actual fixed-coarse SU(2) fibre diagnostic; no period restriction after initialization.
// Build: c++ -O3 -std=c++17 research/frustrated-equilibrium-probe.cpp -o /tmp/ym-probe
#include <array>
#include <vector>
#include <random>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <stdexcept>
#include <string>
using namespace std;
using Q=array<double,4>; using X=array<int,4>;
Q mul(Q a,Q b){return {a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3],a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2],a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1],a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0]};}
Q inv(Q a){return {a[0],-a[1],-a[2],-a[3]};}
double dot(Q a,Q b){double s=0;for(int i=0;i<4;i++)s+=a[i]*b[i];return s;}
Q scale(Q a,double t){for(double &v:a)v*=t;return a;}
Q unit(Q a){return scale(a,1/sqrt(dot(a,a)));}
const Q ONE={1,0,0,0};
void require(bool ok,const char* msg){if(!ok)throw runtime_error(msg);}
Q stereo(double x,double y,double z,double s=1){double r=x*x+y*y+z*z;return {s*(1-r)/(1+r),s*2*x/(1+r),s*2*y/(1+r),s*2*z/(1+r)};}
const int RATIONAL_ROWS[45][4]={{1,-7,10,-2},{1,10,7,0},{1,0,0,0},{1,-7,10,-2},{1,10,7,0},{1,-9,13,-2},{1,13,9,0},{1,0,0,0},{1,0,0,0},{1,-9,-1,-27},{1,-13,0,-27},{1,10,7,0},{1,0,0,0},{1,0,0,0},{1,-13,0,-27},{1,10,7,0},{1,0,0,0},{1,-14,0,-27},{1,13,9,0},{1,0,0,0},{1,0,0,0},{1,-7,10,-2},{1,3,2,0},{1,0,0,0},{1,0,0,0},{1,-7,10,-2},{1,3,2,0},{1,0,0,0},{1,-9,13,-2},{1,4,3,0},{1,0,0,0},{1,0,0,0},{1,5,9,-27},{-1,6,-7,-63},{1,5,13,-26},{-1,10,-12,-62},{1,0,0,0},{1,0,0,0},{1,5,13,-26},{-1,10,-12,-62},{1,0,0,0},{1,5,14,-26},{-1,12,-14,-61},{1,0,0,0},{1,0,0,0}};
const int ALTERNATING_DIRECTIONS[45][3]={{2,1,0},{-1,-1,0},{0,0,0},{2,1,0},{-1,-1,0},{2,1,0},{-1,-1,0},{0,0,0},{0,0,0},{1,2,1},{2,2,0},{-1,-1,0},{0,0,0},{0,0,0},{2,2,0},{-1,-1,0},{0,0,0},{2,2,0},{-2,-1,0},{0,0,0},{0,0,0},{1,1,2},{1,-1,0},{0,0,0},{0,0,0},{1,1,2},{1,-1,0},{0,0,0},{1,1,2},{1,-1,0},{0,0,0},{0,0,0},{-1,3,0},{-2,2,-2},{-1,3,0},{-1,2,-3},{0,0,0},{0,0,0},{-1,3,0},{-1,2,-3},{0,0,0},{-1,3,0},{-1,2,-3},{0,0,0},{0,0,0}};
struct Sampler {
 mt19937_64 g; uniform_real_distribution<double> u{0,1}; normal_distribution<double> n{0,1}; gamma_distribution<double> gamma{1.5,1};
 explicit Sampler(unsigned long long seed):g(seed){}
 Q haar(){return unit({n(g),n(g),n(g),n(g)});}
 Q tilt(Q s,double beta){
  double k=beta*sqrt(dot(s,s)); if(k==0)return haar();
  Q mode=unit(s), q;
  if(k<1){do{q=haar();}while(u(g)>exp(k*(q[0]-1)));}
  else {
   // t=1-q0; density proportional to sqrt(t)*sqrt(2-t)*exp(-k*t).
   double t;do{t=gamma(g)/k;}while(t>2 || u(g)>sqrt(1-t/2));
   double x=n(g),y=n(g),z=n(g),a=sqrt(t*(2-t)/(x*x+y*y+z*z));
   q={1-t,a*x,a*y,a*z};
  }
  return mul(mode,q);
 }
};
struct Face{array<int,4> e;};
struct Inc {int face,pos;};
bool isfree(X x,int d){
 int sum=0;bool higher=false;for(int i=0;i<4;i++){sum+=x[i]%2;if(i>d && x[i]%2)higher=true;}
 return !((x[d]%2==0&&!higher)||(x[d]%2==1&&sum==1));
}
struct Lattice{
 int N,V; vector<Q> q; vector<Face> faces;vector<vector<Inc>> inc;vector<int> freeids, staggerid, statsign;vector<int> fixedsign;
 explicit Lattice(int N):N(N),V(N*N*N*N),q(4*V,ONE),inc(4*V),fixedsign(4*V,0){
  for(int p=0;p<V;p++){
   X x=coord(p);
   for(int d=0;d<4;d++){int e=4*p+d;if(isfree(x,d))freeids.push_back(e);else fixedsign[e]=refsign(x,d);}
   for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
    Face f{{4*p+i,4*shift(p,i)+j,4*shift(p,j)+i,4*p+j}};
    int id=faces.size();faces.push_back(f);
    for(int k=0;k<4;k++)inc[f.e[k]].push_back({id,k});
    if(i==0&&j==1&&x[0]%2==0&&x[1]%2==0&&x[2]%2==0&&x[3]%2==0){staggerid.push_back(id);statsign.push_back((x[0]/2+x[1]/2)%2?-1:1);}
   }
  }
  require(freeids.size()==45u*V/16,"free coordinate count");
  require(staggerid.size()==unsigned(V/16),"stagger count");
  for(auto e:freeids)require(inc[e].size()==6,"staple count");
 }
 X coord(int p){X x;for(int j=3;j>=0;j--){x[j]=p%N;p/=N;}return x;}
 int index(X x){int p=0;for(int v:x)p=p*N+v;return p;}
 int shift(int p,int d,int k=1){X x=coord(p);x[d]=(x[d]+k+N)%N;return index(x);}
 int refsign(X x,int d){return d==1&&x[1]%2&&x[0]/2%2?-1:1;}
 void init(string start,Sampler& r){
  array<array<int,4>,16> ids;for(auto& a:ids)a.fill(-1);
  int cnt=0;for(int p=0;p<16;p++){X x{(p>>3)&1,(p>>2)&1,(p>>1)&1,p&1};for(int d=0;d<4;d++)if(isfree(x,d))ids[p][d]=cnt++;}
  require(cnt==45,"trial index");
  for(int p=0;p<V;p++){X x=coord(p);int k=0;for(int v:x)k=2*k+v%2;
   for(int d=0;d<4;d++){
    int e=p*4+d,id=ids[k][d],R=refsign(x,d);
    if(id<0||start=="center")q[e]=scale(ONE,R);
    else if(start=="random")q[e]=r.haar();
    else {require(start=="plus"||start=="minus","unknown start");
     auto a=RATIONAL_ROWS[id];auto b=ALTERNATING_DIRECTIONS[id];
     double t=(start=="plus"?1.0:-1.0)*((x[0]/2+x[1]/2)%2?-1:1)/16;
     q[e]=scale(mul(stereo(a[1]/64.,a[2]/64.,a[3]/64.,a[0]),stereo(t*b[0],t*b[1],t*b[2])),R);
    }
   }
  }
 }
 Q oriented(Face f,int k){Q a=q[f.e[k]];return k<2?a:inv(a);}
 double trace(int id){auto f=faces[id];return mul(mul(mul(oriented(f,0),oriented(f,1)),oriented(f,2)),oriented(f,3))[0];}
 Q staple(int e){
  Q s={0,0,0,0};for(auto [id,k]:inc[e]){auto f=faces[id];Q w=ONE;for(int j=1;j<4;j++)w=mul(w,oriented(f,(k+j)%4));if(k<2)w=inv(w);for(int j=0;j<4;j++)s[j]+=w[j];}
  return s;
 }
 void audit(Sampler& r){
  for(int k=0;k<100;k++){int e=freeids[r.g()%freeids.size()];auto old=q[e];Q s=staple(e);double a=0,b=0;for(auto i:inc[e])a+=trace(i.face);q[e]=r.haar();for(auto i:inc[e])b+=trace(i.face);
   require(abs(b-a-dot(s,q[e])+dot(s,old))<1e-11,"staple/action mismatch");q[e]=old;
  }
  for(int p=0;p<V;p++){auto x=coord(p);if(x[0]%2||x[1]%2||x[2]%2||x[3]%2)continue;for(int d=0;d<4;d++){Q a=mul(q[4*p+d],q[4*shift(p,d)+d]);require(abs(a[0]-(d==1&&x[0]/2%2?-1:1))<1e-12,"coarse product changed");}}
  for(int e=0;e<4*V;e++){require(abs(dot(q[e],q[e])-1)<1e-10,"nonunit link");if(fixedsign[e])require(q[e]==scale(ONE,fixedsign[e]),"fixed link moved");}
 }
 pair<double,double> obs(){double S=0,F=0;for(int f=0;f<(int)faces.size();f++)S+=1-trace(f);for(size_t i=0;i<staggerid.size();i++)F+=statsign[i]*trace(staggerid[i]);return {S/V,16*F/V};}
 void sweep(Sampler& r,double beta){for(int e:freeids)q[e]=r.tilt(staple(e),beta);}
};
// Compare first and second axial moments to independent deterministic angular quadrature.
void moment_audit(){
 Sampler r(92863);for(double k:{0.,0.5,1.,5.,32.,128.}){
  Q mode=unit({1,2,-3,4});double m=0,m2=0;const int n=100000;
  for(int i=0;i<n;i++){double x=dot(mode,r.tilt(mode,k));m+=x;m2+=x*x;}
  double z=0,a=0,b=0;for(int i=0;i<200000;i++){double t=acos(-1.)*(i+0.5)/200000;double x=cos(t),w=sin(t)*sin(t)*exp(k*(x-1));z+=w;a+=w*x;b+=w*x*x;}
  require(abs(m/n-a/z)<0.008&&abs(m2/n-b/z)<0.008,"conditional moment mismatch");
  cerr<<"moment "<<k<<" "<<m/n<<" "<<a/z<<" "<<m2/n<<" "<<b/z<<"\n";
 }
}
int main(int argc,char**argv){
 try{
  if(argc==2&&string(argv[1])=="audit"){moment_audit();return 0;}
  if(argc!=7)throw runtime_error("usage: N beta start seed sweeps stride");
  int N=stoi(argv[1]),steps=stoi(argv[5]),stride=stoi(argv[6]);double beta=stod(argv[2]);string start=argv[3];auto seed=stoull(argv[4]);
  require(N>=4&&N%4==0&&beta>=0&&steps>0&&stride>0,"invalid run arguments");
  Lattice L(N);Sampler r(seed),audit(seed+1000000);L.init(start,r);L.audit(audit);
  auto initial=L.obs();if(start=="plus"||start=="minus"){require(initial.first<81./320,"trial energy mismatch");require((start=="plus"?1:-1)*initial.second>0.12,"trial order mismatch");}
  cout<<setprecision(12);
  for(int step=0;step<=steps;step++){
   if(step%stride==0){auto [e,f]=L.obs();cout<<N<<","<<beta<<","<<start<<","<<seed<<","<<step<<","<<e<<","<<f<<"\n";}
   if(step<steps)L.sweep(r,beta);
  }
  L.audit(audit);
 }catch(exception& e){cerr<<e.what()<<"\n";return 1;}
}
