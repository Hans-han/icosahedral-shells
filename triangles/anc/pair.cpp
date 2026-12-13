// Contact types by integral enclosures. Unit of length is one millionth.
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
long long totals[16],hits[2];
bool adjacent(int i,int j){return i!=j&&u[i].dot(u[j])>0;}
bool done(Box b,int q){
 V x[13];I e[13];
 int count=0;int ids[12],js[12];
 for(int i=1;i<=12;i++){
 x[i]=O+chart(b.rot(O-p[i]),q);
 e[i]=b.motion(O-p[i])+4*tol+14;
 if(e[i]>=sep/2)return false;
 for(int j=1;j<=12;j++){
 I d=(x[i]-p[j]).q();
 if(d<sq(sep-e[i])){
 if(d>sq(e[i])||(i==12&&j==12))return true;
 if(i==12||j==12)return false;
 ids[count]=i;js[count]=j;++count;break;
 }
 }
 }
 // avoid missing coincidences: separation between rounded template sites >.96
 if(!count){
 if((x[12].q()>sq(1780000+e[12])) && chart(b.rot(n),q).dot(n)/S-b.motion(n)-14>680000){hits[0]++;return true;}
 return false;
 }
 if(count!=2)return false;
 if(!adjacent(0,ids[0])||!adjacent(0,ids[1])||!adjacent(ids[0],ids[1])||
 !adjacent(0,js[0])||!adjacent(0,js[1])||!adjacent(js[0],js[1]))return false;
 if(x[12].q()<sq(1506000+e[12])||x[12].q()>sq(1580000-e[12]))return false;
 hits[1]++;return true;
}
void rec(Box b,int k,int q){
 ++totals[k];if(done(b,q))return;
 if(k>=11){cerr<<"failure "<<b.b.x<<" "<<b.b.y<<" "<<b.b.z<<" chart "<<q<<endl;exit(1);}
 for(int i:{-1,1})for(int j:{-1,1})for(int z:{-1,1})rec({b.b*2+V{i,j,z},b.f*2},k+1,q);
}
int main(){setup();for(int i=0;i<4;i++)rec({{0,0,0},1},0,i);
 for(int k=0;totals[k];k++)cout<<k<<" "<<totals[k]<<endl;
 cout<<hits[0]<<" single "<<hits[1]<<" face"<<endl;}
