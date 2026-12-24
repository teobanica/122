// nvcc -O3 -arch=sm_86 rank_gpu.cu -o rank_gpu
// Northwest rank profiles by row operations
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#define CHECK(x) do{cudaError_t e=(x); if(e!=cudaSuccess){fprintf(stderr,"%s\n",cudaGetErrorString(e));exit(2);}}while(0)
template<int P> __global__ void run(int lo,int hi,unsigned *out){
 constexpr int R=(P-3)/2;
 int n=lo+int(blockIdx.x*blockDim.x+threadIdx.x);
 if(n>=hi)return;
 int s[P], M[R][R]={};
 for(int j=0;j<P;j++)s[j]=j;
 // Factorial number system, fixing 0 and 1
 for(int j=P-1;j>=3;--j){
  int t=n%(j-1)+2; n/=j-1;
  int x=s[t];s[t]=s[j];s[j]=x;
 }
 for(int j=1;j<P;++j){
  int u=s[j];
  for(int a=0;a<R;++a){
   int v=j;
   for(int b=0;b<R;++b){M[a][b]+=u*v;v=v*j%P;}
   u=u*s[j]%P;
  }
 }
 for(int a=0;a<R;++a)for(int b=0;b<R;++b) M[a][b]%=P;
 // Fraction-free elimination with nonzero pivots in F_P.
 int key=0,place=1;
 for(int r=0;r<R;r++){
   int j=0;while(j<R && !M[r][j])j++;
   if(j<R){
    key+=(j+1)*place;
    int pivot=M[r][j];
    for(int i=r+1;i<R;i++){
      int v=M[i][j];
      for(int b=0;b<R;b++)M[i][b]=(pivot*M[i][b]+P*P-v*M[r][b])%P;
    }
   }
   place*=R+1;
 }
 atomicAdd(out+key,1u);
}
template<int P> void check(){
 int N=1;for(int i=2;i<=P-2;i++)N*=i;
 unsigned *d,ans[7776]; CHECK(cudaMalloc(&d,sizeof(ans)));CHECK(cudaMemset(d,0,sizeof(ans)));
 for(int i=0;i<N;i+=131072){
   int end=i+131072<N?i+131072:N;
   run<P><<<(end-i+127)/128,128>>>(i,end,d);
   CHECK(cudaGetLastError()); CHECK(cudaDeviceSynchronize());
 }
 CHECK(cudaMemcpy(ans,d,sizeof(ans),cudaMemcpyDeviceToHost)); CHECK(cudaFree(d));
 int total=0;
 for(int j=0;j<7776;j++)if(ans[j]){printf("%d %d %u\n",P,j,ans[j]);total+=ans[j];}
 if(total!=N)exit(3);
}
int main(){
 cudaDeviceProp info;CHECK(cudaGetDeviceProperties(&info,0));fprintf(stderr,"%s\n",info.name);
 check<5>();check<7>();check<11>();check<13>();
}


