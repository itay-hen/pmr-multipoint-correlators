// Three-point Matsubara correlators with tagged hops on the ring H=-J sum ZZ -h sum Z -G sum X.
// Event-time estimators. Cases: 0: X0,X1,X2   1: Z0,X1,Z2   2: X0,X0,X1 (distinct tags on site 0).
// usage: tagged N beta J h G batches per sweeps seed ; columns: batch case freq Re Im |x|^2
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
typedef double complex cd;
static uint64_t S[4];
static uint64_t rotl(uint64_t x,int k){return(x<<k)|(x>>(64-k));}
static uint64_t nxt(){uint64_t r=rotl(S[1]*5,7)*9,t=S[1]<<17;S[2]^=S[0];S[3]^=S[1];S[1]^=S[2];S[0]^=S[3];S[2]^=t;S[3]=rotl(S[3],45);return r;}
static double U(){return((nxt()>>11)+0.5)*0x1p-53;}
static void seed(uint64_t s){for(int i=0;i<4;i++){s+=0x9e3779b97f4a7c15ULL;uint64_t z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;S[i]=z^(z>>31);}}
static int pois(double m){double L=0;int k=0;for(;;){L-=log(U());if(L>m)return k;k++;}}
static double now(){struct timespec t;clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t);return t.tv_sec+1e-9*t.tv_nsec;}
#define NF 4
static const int FR[NF][2]={{0,0},{1,0},{1,-1},{2,-1}};
#define MN 128
#define MK 4096
static int N;static double J,h,G,beta;
static int s0[MN],nk[MN];static double kt[MN][512];
static double integ(int i,double t){double a=0,p=0;int s=s0[i];for(int k=0;k<nk[i]&&kt[i][k]<t;k++){a+=s*(kt[i][k]-p);p=kt[i][k];s=-s;}return a+s*(t-p);}
static int cmp(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return(x>y)-(x<y);}
static void site(int i){
  double c[1024];int n=nk[i];memcpy(c,kt[i],n*sizeof(double));int m=pois(beta*G);
  if(n+m>=500){fprintf(stderr,"overflow\n");exit(1);}
  for(int k=0;k<m;k++)c[n++]=beta*U();
  qsort(c,n,sizeof(double),cmp);int l=(i+N-1)%N,r=(i+1)%N;double F[1025],tot;
  for(int k=0;k<n;k++)F[k]=h*c[k]+J*(integ(l,c[k])+integ(r,c[k]));
  tot=h*beta+J*(integ(l,beta)+integ(r,beta));
  if(n==0){s0[i]=U()<1/(1+exp(-2*tot))?1:-1;nk[i]=0;return;}
  int sp[1024];                      // segment k: (c[k-1],c[k]), segment 0 wraps
  for(int k=0;k<n;k++){double f=k?F[k]-F[k-1]:F[0]+tot-F[n-1];sp[k]=U()<1/(1+exp(-2*f))?1:-1;}
  s0[i]=sp[0];int o=0;for(int k=0;k<n;k++)if(sp[(k+1)%n]!=sp[k])kt[i][o++]=c[k];
  nk[i]=o;}

static cd tag(int i,double o){cd a=0;for(int k=0;k<nk[i];k++)a+=cexp(I*o*kt[i][k]);return a;}
static cd diag(int i,double o){cd a=0;double p=0;int s=s0[i];for(int k=0;k<=nk[i];k++){double t=k<nk[i]?kt[i][k]:beta;
  a+=s*(o==0?(cd)(t-p):(cexp(I*o*t)-cexp(I*o*p))/(I*o));p=t;s=-s;}return a;}
int main(int c,char**a){N=atoi(a[1]);beta=atof(a[2]);J=atof(a[3]);h=atof(a[4]);G=atof(a[5]);int nb=atoi(a[6]),per=atoi(a[7]),sw=atoi(a[8]);seed(strtoull(a[9],0,10));
  for(int i=0;i<N;i++){s0[i]=U()<.5?1:-1;nk[i]=0;}
  for(int s=0;s<2000;s++)for(int i=0;i<N;i++)site(i);
  double om=2*M_PI/beta;
  for(int B=0;B<nb;B++){cd m[3][NF]={0};double v[3][NF]={0};
    for(int it=0;it<per;it++){for(int s=0;s<sw;s++)for(int i=0;i<N;i++)site(i);
      for(int f=0;f<NF;f++){double o1=om*FR[f][0],o2=om*FR[f][1],o3=-o1-o2;cd x[3];
        x[0]=tag(0,o1)*tag(1,o2)*tag(2,o3)/(beta*G*G*G);
        x[1]=diag(0,o1)*tag(1,o2)*diag(2,o3)/(beta*G);
        x[2]=(tag(0,o1)*tag(0,o2)-tag(0,o1+o2))*tag(1,o3)/(beta*G*G*G);
        for(int k=0;k<3;k++){m[k][f]+=x[k];v[k][f]+=creal(x[k]*conj(x[k]));}}}
    for(int k=0;k<3;k++)for(int f=0;f<NF;f++)printf("%d %d %d %.15g %.15g %.15g\n",B,k,f,creal(m[k][f])/per,cimag(m[k][f])/per,v[k][f]/per);}
  return 0;}
