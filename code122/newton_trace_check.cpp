// Independent check of all 14 frequencies. GNU C++17, -O3.
// Triples printed are 6 times the first three scaled slopes.
// Characteristic coefficients here come from traces, not minor sums.
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using V=vector<int>;

// Synthetic division by Z-1 after subtracting the top coefficient
// times Phi_7. Cap at 3k<=9 so multiples of 49 may be ignored.
int v(int *c,int k){
 int p[7];for(int i=0;i<7;i++)p[i]=c[i]-c[6];
 int h=k*3;
 for(int j=0;j<6;j++){
   int a=0;for(int i=0;i<6;i++)a+=p[i];
   if(a%7!=0)h=min(h,j);
   else if(a%49!=0)h=min(h,j+6);
   for(int i=4;i>=0;i--)p[i]+=p[i+1];
   for(int i=0;i<5;i++)p[i]=p[i+1];
   p[5]=0;
 }
 return h;
}
int main(){
 V s={0,1,2,3,4,5,6}; map<V,long long> cnt;
 do {
    // Only the least tuple in each normalized affine orbit.
    int mul=0; bool least=true;
    for(int b=0;b<7;b++)for(int a=1;a<=6;a++) {
     int z=1;while(((s[(a+b)%7]+7-s[b])*z)%7!=1)z++;
     V t(7);for(int i=0;i<7;i++)t[i]=z*(7+s[(i*a+b)%7]-s[b])%7;
     if(t<s)least=false;
     if(t==s)mul++;
    }
    if(!least)continue;
    int q[7][7];
    for(int num=0;num<117649;num++) {
     int t=num;for(int j=0;j<7;j++){int tau=j?t%7:0;if(j)t/=7;for(int i=0;i<7;i++)q[i][j]=(tau+i*s[j])%7;}
     int t1[7]={},t2[7]={},t3[7]={},e2[7]={},e3[7]={};
     for(int i=0;i<7;i++){
      t1[q[i][i]]++;
      for(int j=0;j<7;j++){
       t2[(q[i][j]+q[j][i])%7]++;
       for(int k=0;k<7;k++)t3[(q[i][j]+q[j][k]+q[k][i])%7]++;
      }
     }
     // Newton identities in the group ring. e2 and e3 scaled by 2! and 3!.
     for(int i=0;i<7;i++)for(int j=0;j<7;j++)e2[(i+j)%7]+=t1[i]*t1[j];
     for(int i=0;i<7;i++){e2[i]-=t2[i];e3[i]+=2*t3[i];}
     for(int i=0;i<7;i++)for(int j=0;j<7;j++)e3[(i+j)%7]+=t1[i]*(e2[j]-2*t2[j]);
     V y={0,v(t1,1),v(e2,2),v(e3,3)};
     V output;
     // Symmetry reduces to the first 3 coefficients and a slope cap 3.
     for(int i=0;i<3;i++) {
      int h=18;
      for(int j=i+1;j<=3;j++)h=min(h,(6*y[j]-accumulate(output.begin(),output.end(),0))/(j-i));
      output.push_back(h);
     }
     cnt[output]+=1764/mul;
    }
 }while(next_permutation(s.begin()+2,s.end()));
 long long total=0;
 for(auto &e:cnt){for(int i:e.first)cout<<i<<" ";cout<<": "<<e.second<<"\n";total+=e.second;}
 assert(total==592950960LL && cnt.size()==14);
}
