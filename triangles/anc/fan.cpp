// Fan bound by integral enclosures. Unit of length is one millionth.
// Template index 0 is the first anchor, 6 the second, 12 the center.
// The four quaternion charts can include boundary rotations more than once.
#include <cstdlib>
#include <array>
#include <iostream>
#include <vector>
#include <cstdint>
#include <cassert>
#include <algorithm>
#ifdef NDEBUG
#error Assertions required
#endif
using namespace std;
using I=int64_t;
constexpr I S=1000000, sep=756000,tol=4000;
struct V{
 I x,y,z;
 V operator+(V v)const{return{x+v.x,y+v.y,z+v.z};}
 V operator-(V v)const{return{x-v.x,y-v.y,z-v.z};}
 V operator*(I k)const{return{x*k,y*k,z*k};}
 V operator/(I k)const{return{x/k,y/k,z/k};}
 V cross(V b)const{return{y*b.z-z*b.y,z*b.x-x*b.z,x*b.y-y*b.x};}
 I dot(V b)const{return x*b.x+y*b.y+z*b.z;}
 I q()const{return dot(*this);}
 V flip()const{return{x,-y,z};}
};
constexpr V O={0,-509782,824844},n={0,-525731,850651},a={0,850651,525731};
V p[13],u[13];
void setup(){
 int i=0;
 for(I x:{-1,1})for(I y:{1,-1}){
 V b={0,x*509782,y*824844},v={0,x*525731,y*850651};
 for(int k=0;k<3;k++){
 p[i]=b;u[i++]=v;
 b={b.z,b.x,b.y};v={v.z,v.x,v.y};
 }}
 assert(i==12&&(p[0]-O).q()==0);
}
inline I sq(I a){return a*a;}
I root(I t){
 I m=I(__builtin_sqrt(double(t))); // seed only, exact integer correction below
 while(sq(m)<t)m++;
 while(m>0&&sq(m-1)>=t)m--;
 return m;
}
struct Box{
 V b;I f;
 I den()const{return b.q()+f*f;}
 V rot(V v)const{return v+b.cross(v*f+b.cross(v))*2/den();}
 I motion(V v)const{return root((12*v.q()+den()-1)/den());}
};
struct Star { V x[13]; I err[13]; } base;
long long calls[20];
V chart(V v,int q){
 if(q==0)return v;
 if(q==1)return{v.x,-v.y,-v.z};
 if(q==2)return{-v.x,v.y,-v.z};
 return{-v.x,-v.y,v.z};
}
bool possible(Box b,int k,int q,const Star& bstar,int i,int j){
 ++calls[k];
 V shift=p[i];

 for(int l0=1;l0<=12;++l0){
 int l=l0==1?6:l0==6?1:l0; V d=p[l]-O;
 V x=shift+chart(b.rot(d),q);
 I e=b.motion(d)+3*tol+12;
 if(l==6){
 if((x-bstar.x[j]).q()>sq(e+bstar.err[j]))return false;
 continue;
 }
 if(e+2*tol>=sep)continue;

 for(int side=0;side<=1;side++){
 const Star& w=side?bstar:base;
 for(int t=side;t<=12;t++){
 if(t==(side?j:i))continue;
 I er=e+w.err[t];if(er>=sep)continue;
 V r=w.x[t]-x;
 I q0=r.q();if(q0<sq(sep-er))return false;

 }
 }
 }
 if(k>=9)return true;
 for(int x:{-1,1})for(int y:{-1,1})for(int z:{-1,1})
 if(possible({b.b*2+V{x,y,z},2*b.f},k+1,q,bstar,i,j))return true;
 return false;
}
bool third(const Star& w,int i,int j){
 for(int h=0;h<4;h++)if(possible({{0,0,0},1},0,h,w,i,j))return true;
 return false;
}
int ids[5]; long long stats[30];
bool mk(Box b,Star& y,int chartid){
 V t=chart(b.rot(n),chartid);
 if(t.dot(n)/S+b.motion(n)+14<680000)return false;
 for(int i=1;i<=12;i++){
 y.x[i]=O+chart(b.rot(O-p[i]),chartid);
 y.err[i]=3*tol+12+b.motion(O-p[i]);
 for(int j=1;j<=12;j++){
 I e=y.err[i]+base.err[j];
 if(e<sep && (y.x[i]-base.x[j]).q()<sq(sep-e))return false;
 }}
 return true;
}
void rec(Box b,int k,int chartid){
 ++stats[k];
 Star s{};if(!mk(b,s,chartid))return;
 int m=0;
 for(int i:ids){
 bool ok=false;
 for(int j:ids){
 I e=s.err[j]+3*tol+5;
 I q=(s.x[j]-p[i]).q();
 if(q<=sq(1019564+e)&&(e>1019563 || q>=sq(1019563-e)))ok=true;
 }
 m+=ok;
 }
 if(m<3)return;
 if(k>=8){
 int nn=0;
 for(int i:ids){
 for(int j:ids){
 I e=s.err[j]+3*tol+5;
 I q=(s.x[j]-p[i]).q();
 if(q<=sq(1019564+e)&&(e>1019563 || q>=sq(1019563-e))&&third(s,i,j)){++nn;break;}
 }}
 if(nn<3)return;
 }
 if(k>=10){cout<<"fail "<<k<<" "<<b.b.x<<" "<<b.b.y<<" "<<b.b.z<<endl;exit(1);}
 for(int i:{-1,1})for(int j:{-1,1})for(int k0:{-1,1})rec({b.b*2+V{i,j,k0},2*b.f},k+1,chartid);
}
int main(){
 setup();base.x[0]=O;base.err[0]=tol+2;assert((p[6]-O).q()<sq(1020000));int z=0;for(int i=1;i<=12;i++){base.x[i]=p[i];base.err[i]=tol+2;
 if(i<12&&n.dot(u[i])>0)ids[z++]=i;}
 assert(z==5);
 for(int h=0;h<4;h++)rec({{0,0,0},1},0,h);
 for(int k=0;calls[k];++k)cout<<"inner "<<k<<" "<<calls[k]<<endl;
 for(int k=0;stats[k];++k)cout<<k<<" "<<stats[k]<<endl;
}
