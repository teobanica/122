// A separate CPU verification. Lexicographic order and modular inverses.
#include <algorithm>
#include <iostream>
#include <numeric>
using namespace std;
template<int p> void verify(){
 constexpr int r=(p-3)/2;
 int inv[p]={},prod[p][p][r][r]={},s[p],hist[r+1]={};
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
   for(int a=1;a<p;a++)for(int i=0;i<r;i++)for(int j=0;j<r;j++)m[i][j]+=prod[a][s[a]][i][j];
   int k=0;
   for(;k<r;k++){
     int z=inv[m[k][k]%p];if(!z)break;
     for(int i=k+1;i<r;i++){
       int c=p-m[i][k]*z%p;
       for(int j=k+1;j<r;j++)m[i][j]=(m[i][j]+c*m[k][j])%p;
     }
   }
   ++hist[k];
 }while(next_permutation(s+2,s+p));
 cout<<p<<" "<<accumulate(hist,hist+r+1,0);
 for(int z:hist)cout<<" "<<z;cout<<endl;
}
int main(){verify<5>();verify<7>();verify<11>();verify<13>();}
