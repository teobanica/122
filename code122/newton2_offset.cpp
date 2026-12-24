#include <algorithm>
#include <iostream>
#include <numeric>
#include <cassert>
#include <vector>
#include <set>
#include <map>
using namespace std;
using ll=long long;
using wide=__int128;
using V=vector<int>;
string str(wide n){if(n<10)return string(1,char('0'+n));return str(n/10)+char('0'+n%10);}
int p,d,N,iv[16],ns[16],nonres;
ll ways[16][2][16];
struct Mat{int a[16][16]={};};
ll power(int x,int k){ll v=1;while(k--)v*=x;return v;}
void init(int prime){
 p=prime; d=p-1; N=(p-3)/2;
 for(int i=1;i<p;i++){iv[i]=power(i,p-2)%p;ns[i]=1;}
 for(int i=1;i<p;i++)ns[i*i%p]=0;
 nonres=2;while(!ns[nonres])nonres++;
 for(int r=0;r<=d;r++)for(int q=0;q<2;q++)for(int a=0;a<p;a++){
  ll &v=ways[r][q][a];v=0;
  if(r==0){v=(a==0);continue;}
  for(int i=0;i<p;i++) v+=ways[r-1][0][(a+(q?nonres:1)*i*i)%p];
 }
}
int det(const Mat &A,V rows,V cols){
 int n=rows.size();if(n==0)return 1;
 int v=0,i=rows.back();rows.pop_back();
 for(int j=0;j<n;j++){
  V c=cols;c.erase(c.begin()+j);
  v+=(((n-1-j)%2)?-1:1)*A.a[i][cols[j]]*det(A,rows,c);
 }
 return (v%p+p)%p;
}
ll zeros(Mat A){ // homogeneous coordinates [1,tau_1,...,tau_d]
 int rank=0,cls=0;
 for(int k=1;k<=d;k++){
  int i=k;while(i<=d&&!A.a[i][i])i++;
  if(i>d){
   bool found=false;
   for(i=k;i<=d&&!found;i++)for(int j=i+1;j<=d;j++)if(A.a[i][j]){
     for(int a=0;a<=d;a++)A.a[i][a]=(A.a[i][a]+A.a[j][a])%p;
     for(int a=0;a<=d;a++)A.a[a][i]=(A.a[a][i]+A.a[a][j])%p;
     found=true;break;
   }
   if(!found)break;
   --i;
  }
  if(i!=k){for(int j=0;j<=d;j++)swap(A.a[i][j],A.a[k][j]);for(int j=0;j<=d;j++)swap(A.a[j][i],A.a[j][k]);}
  int h=A.a[k][k];assert(h!=0);
  cls^=ns[h];rank++;
  for(int i=0;i<=d;i++)if(i==0||i>k){
   int v=(p-A.a[i][k])*iv[h]%p;
   for(int j=0;j<=d;j++)if(j==0||j>k)A.a[i][j]=(A.a[i][j]+v*A.a[k][j])%p;
  }
 }
 for(int j=rank+1;j<=d;j++)if(A.a[0][j])return power(p,d-1);
 return ways[rank][cls][A.a[0][0]]*power(p,d-rank);
}
ll count_nonzero(const V &s){
 Mat B,F[8];
 for(int i=1;i<p;i++)F[1].a[0][i]=F[1].a[i][0]=iv[2];
 for(int a=1;a<=N+1;a++)for(int b=1;b<=N+1;b++)
 for(int i=1;i<p;i++)B.a[a][b]=(B.a[a][b]+power(s[i],a)*power(i,b))%p;
 for(int r=2;r<=N;r++){
  V I(r);iota(I.begin(),I.end(),1);
  assert(det(B,I,I)==0);
  V J=I;J.back()++;
  int e=det(B,J,J)*iv[r+1]%p;
  Mat D;
  for(int a=1;a<=r;a++)for(int b=1;b<=r;b++){
   V u=I,v=I;u.erase(u.begin()+a-1);v.erase(v.begin()+b-1);
   int co=det(B,u,v);if((a+b)%2)co=(p-co)%p;
   if(co)for(int i=1;i<p;i++)for(int j=1;j<p;j++)
    D.a[i][j]=(D.a[i][j]+co*(power(s[j],a)%p)*((power(j,b)%p+p-power(i,b)%p)%p))%p;
  }
  bool zero=!e;
  for(int i=1;i<p;i++){
   F[r].a[0][i]=F[r].a[i][0]=e*iv[2]%p;
   for(int j=1;j<p;j++){F[r].a[i][j]=(D.a[i][j]+D.a[j][i])*iv[2]%p;zero&=F[r].a[i][j]==0;}
  }
  if(zero)return 0;
 }
 ll space=power(p,d);wide total=wide(space)*power(p-1,N);
 for(int first=1;first<=N;first++)
 for(int h=0;h<power(p,N-first);h++){
  int bits=h;Mat A=F[first];int weight=-power(p-1,first-1);
  for(int j=first+1;j<=N;j++){
   int t=bits%p;bits/=p;
   weight*=t?-1:p-1;
   if(t)for(int a=0;a<p;a++)for(int b=0;b<p;b++)A.a[a][b]=(A.a[a][b]+t*F[j].a[a][b])%p;
  }
  total+=wide(weight)*(p*zeros(A)-space);
 }
 assert(total>=0&&total%power(p,N)==0&&total<=wide(space)*power(p,N));
 return total/power(p,N);
}
void representatives(int q,const set<V>&input){
 init(q);set<V> seen;int n=0;wide ans=0;
 for(const auto&s:input){
  if(seen.count(s))continue;
  set<V> orbit;
  for(int a=1;a<p;a++)for(int b=0;b<p;b++){
    V h(p);int c=iv[(s[(a+b)%p]+p-s[b])%p];
    for(int j=0;j<p;j++)h[j]=(s[(a*j+b)%p]+p-s[b])*c%p;
    orbit.insert(h);
  }
  seen.insert(orbit.begin(),orbit.end());
  ll count=count_nonzero(s);
  cout<<"orbit";for(int x:s)cout<<" "<<x;cout<<" multiplicity="<<orbit.size()<<" phases="<<count<<"\n";
  ans+=wide(count)*orbit.size()*p*(p-1);n++;
 }
 assert(seen==input);
 cout<<"p="<<p<<" permutations="<<seen.size()<<" orbits="<<n<<" T_nonzero="<<str(ans)<<endl;
}
template<int p> void verify(){
 constexpr int r=(p-3)/2;
 int inv[p]={},prod[p][p][r][r]={},s[p];
 for(int a=1;a<p;a++)for(int b=1;b<p;b++){
   if(a*b%p==1)inv[a]=b;
   int w=a;
   for(int i=0;i<r;i++,w=w*a%p){
     int v=w;for(int j=0;j<r;j++)prod[a][b][i][j]=v=v*b%p;
   }
 }
 set<V> pool; iota(s,s+p,0);
 do{
   int t=0;for(int a=1;a<p;a++)t+=a*s[a];
   if(t%p)continue;
   int m[r][r]={},z=0,used=0;
   for(int a=1;a<p;a++)for(int i=0;i<r;i++)for(int j=0;j<r;j++)m[i][j]+=prod[a][s[a]][i][j];
   bool ok=true;
   for(int i=0;i<r;i++){
      int k=0;while(k<r && !(m[i][k]%p))++k;
      if(k==r)continue;
      int c=inv[m[i][k]%p];
      for(int j=i+1;j<r;j++){
        int v=p-m[j][k]*c%p;
        for(int u=k;u<r;u++)m[j][u]=(m[j][u]+v*m[i][u])%p;
      }
      used|=(1<<k);
      if(used==(2<<i)-1){ok=false;break;}
   }
   if(ok)pool.insert(V(s,s+p));
 }while(next_permutation(s+2,s+p)); representatives(p,pool);
}
int main(){verify<7>();verify<11>();verify<13>();}
