// A separate CPU verification. Lexicographic order and modular inverses.
#include <algorithm>
#include <iostream>
#include <numeric>
using namespace std;
template<int p> void verify(){
 constexpr int r=(p-3)/2;
 int inv[p]={},prod[p][p][r][r]={},s[p],hist[7776]={};
 for(int a=1;a<p;a++)for(int b=1;b<p;b++){
   if(a*b%p==1)inv[a]=b;
   int w=a;
   for(int i=0;i<r;i++,w=w*a%p){
     int v=w;for(int j=0;j<r;j++)prod[a][b][i][j]=v=v*b%p;
   }
 }
 iota(s,s+p,0);
 do{
   int m[r][r]={};
   for(int a=1;a<p;a++)for(int i=0;i<r;i++)for(int j=0;j<r;j++)m[i][j]+=prod[s[a]][a][i][j];
   int cols[r]={},key=0;
   for(int j=0;j<r;j++){
     int i=0;while(i<r && m[i][j]%p==0)i++;
     if(i==r)continue;
     cols[i]=j+1;
     int z=inv[m[i][j]%p];
     for(int b=j+1;b<r;b++){
       int c=p-m[i][b]*z%p;
       for(int a=0;a<r;a++)m[a][b]=(m[a][b]+c*m[a][j])%p;
     }
   }
   for(int i=r-1;i>=0;i--)key=key*(r+1)+cols[i];
   ++hist[key];
 }while(next_permutation(s+2,s+p));
 for(int i=0;i<7776;i++)if(hist[i])cout<<p<<" "<<i<<" "<<hist[i]<<"\n";
}
int main(){verify<5>();verify<7>();verify<11>();verify<13>();}
