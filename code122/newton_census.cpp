// Exact normalized Fourier-family census. C++17.
// g++ -O3 -std=c++17 newton_census.cpp -o census && ./census
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using ll=long long;
using V=vector<int>;
using Freq=map<V,ll>;
int fact(int n){return n?n*fact(n-1):1;}
int power(int a,int n){int b=1;while(n--)b*=a;return b;}
int p,m,C[8][8]={};
struct Term{int e,sign,mask;};
// Capped at the height of the straight polygon.
int height(int k,const int *h){
    int best=k*m;
    for(int i=0;i<p-1;i++){
        int q=0;
        for(int j=i;j<p-1;j++)q+=C[j][i]*(h[j]-h[p-1]);
        if(q!=0){
            int u=i;
            while(q%p==0){u+=p-1;q/=p;}
            best=min(best,u);
        }
    }
    return best;
}
V slopes(const V &y){
    V a,ans;
    for(int i=0;i<=p;i++){
        while(a.size()>=2){
            int j=a.back(),k=a[a.size()-2];
            if((y[j]-y[k])*(i-j)<(y[i]-y[j])*(j-k))break;
            a.pop_back();
        }
        a.push_back(i);
    }
    for(size_t t=1;t<a.size();t++){
        int i=a[t-1],j=a[t],n=6*(y[j]-y[i]);assert(n%(j-i)==0);
        ans.insert(ans.end(),j-i,n/(j-i));
    }
    return ans;
}
void print(const Freq &freq){
    for(const auto &[v,n]:freq){
        for(int k:v){
            int d=gcd(6,k);
            cout<<k/d;if(d!=6)cout<<"/"<<6/d;cout<<" ";
        }
        cout<<" | "<<n<<"\n";
    }
}
Freq single(const V &s){
    vector<Term> terms[4];
    for(int k=1;k<=m;k++){
        for(int mask=1;mask<(1<<p);mask++){
            V row;for(int j=0;j<p;j++)if(mask>>j&1)row.push_back(j);
            if(int(row.size())!=k)continue;
            V col=row;
            do{
                int e=0,sign=1;
                for(int i=0;i<k;i++){
                    e+=row[i]*s[col[i]];
                    for(int j=0;j<i;j++)if(col[j]>col[i])sign=-sign;
                }
                terms[k].push_back({e%p,sign,mask});
            }while(next_permutation(col.begin(),col.end()));
        }
        assert(terms[k].size()==size_t(fact(p)/fact(p-k)));
    }
    V y(p+1);y[p]=p*m;
    int sums[128]={},a[7]={};
    Freq freq;
    for(int index=0;index<power(p,p-1);index++){
        int x=index;
        for(int i=1;i<p;i++){a[i]=x%p;x/=p;}
        for(int mask=1;mask<(1<<p);mask++){
            int h=__builtin_ctz(unsigned(mask));
            sums[mask]=(sums[mask&(mask-1)]+a[h])%p;
        }
        for(int k=1;k<=m;k++){
            int hist[7]={};
            for(auto t:terms[k]){
                int e=t.e+sums[t.mask];
                hist[e<p?e:e-p]+=t.sign;
            }
            y[k]=height(k,hist);
            y[p-k]=y[k]+(p-2*k)*m;
        }
        ++freq[slopes(y)];
    }
    return freq;
}
int main(){
    for(int i=0;i<8;i++){C[i][0]=1;for(int j=1;j<=i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}
    for(int prime:{5,7}){
        p=prime;m=(p-1)/2;
        V s(p),inversion(p);iota(s.begin(),s.end(),0);
        for(int i=1;i<p;i++)inversion[i]=power(i,p-2)%p;
        Freq total;set<V> seen;int n=0;ll all=0;
        do{
            if(seen.count(s))continue;
            set<V> orbit;
            for(int a=1;a<p;a++)for(int b=0;b<p;b++){
                int c=power((p+s[(a+b)%p]-s[b])%p,p-2)%p;V t(p);
                for(int j=0;j<p;j++)t[j]=c*(p+s[(a*j+b)%p]-s[b])%p;
                orbit.insert(t);
            }
            for(const auto &t:orbit){assert(!seen.count(t));seen.insert(t);}
            Freq sub=single(s);
            if(orbit.count(inversion)){cout<<"p="<<p<<" inversion only\n";print(sub);}
            ++n;
            for(const auto &[v,f]:sub){
                ll wf=f*p*(p-1)*ll(orbit.size());total[v]+=wf;all+=wf;
            }
        }while(next_permutation(s.begin()+2,s.end()));
        assert(int(seen.size())==fact(p-2));
        assert(all==ll(fact(p))*power(p,p-1));
        cout<<"p="<<p<<" representatives="<<n<<" total="<<all<<"\n";print(total);
    }
}
