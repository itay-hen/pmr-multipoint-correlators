// Three-point Matsubara correlators of a spin ring. Two programs in one file.
//  thermal: H=-J sum Z Z -h sum Z -G sum X ; A1=Z_0,A2=Z_1,A3=Z_2. PMR words from the continuous-time
//           thermal ensemble (single-site worldline heat bath; event times are used only to order the word).
//           Word estimator = layered exponential / thermal divided difference. Path estimator = event times kept.
//  direct : H=-J sum Z Z -G sum X_j X_{j+1} ; A1=X_0,A2=X_1,A3=X_0X_1. Independent full-support sampler.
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
static int WORD=1;static int N;static double J,h,G,beta;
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
typedef struct{double t;int i;}ev;static int ecmp(const void*a,const void*b){double x=((ev*)a)->t,y=((ev*)b)->t;return(x>y)-(x<y);}
// corner of exp(K): layers 0 -> {1,2} -> 3; diag d[k]+i w_l ; hop c ; couplings b*a2,b*a1 etc.
static cd corner(int q,const double*d,const double*w,double c,const double*a1,const double*a2,double b){
  static cd v[4][MK],u[4][MK];int n=q+1;double dm=0;for(int k=0;k<n;k++)if(d[k]>dm)dm=d[k];
  double wm=0;for(int l=0;l<4;l++)if(fabs(w[l])>wm)wm=fabs(w[l]);
  for(int l=0;l<4;l++)for(int k=0;k<n;k++)v[l][k]=0;
  v[0][0]=1;cd s=0;double nr=dm+wm+c+2*b;int T=(int)(nr+12*sqrt(nr)+40+q);
  for(int j=1;j<=T;j++){double f=1.0/j;
    for(int l=0;l<4;l++){cd iw=I*w[l];for(int k=0;k<n;k++){cd x=v[l][k]*(d[k]+iw);if(k)x+=c*v[l][k-1];
      if(l==1)x+=b*a2[k]*v[0][k];if(l==2)x+=b*a1[k]*v[0][k];if(l==3)x+=b*(a1[k]*v[1][k]+a2[k]*v[2][k]);u[l][k]=x*f;}}
    for(int l=0;l<4;l++)memcpy(v[l],u[l],n*sizeof(cd));s+=v[3][n-1];}
  return s;}
static double plain(int q,const double*d,double c){static double v[MK];int n=q+1;double dm=0;for(int k=0;k<n;k++)if(d[k]>dm)dm=d[k];
  memset(v,0,n*sizeof(double));v[0]=1;double s=(q==0);double nr=dm+c;int T=(int)(nr+12*sqrt(nr)+40+q);
  for(int j=1;j<=T;j++){for(int k=n-1;k>=0;k--)v[k]=(v[k]*d[k]+(k?c*v[k-1]:0))/j;s+=v[n-1];}return s;}
#ifdef PMR_V37
extern int v37_worldline(int,double,double,double,double,int*,int*,double (*)[512],uint64_t);
#endif
static int thermal(int nb,int per,int sweeps){
#ifdef PMR_V37
  long collective_changes=0;
#endif
  for(int i=0;i<N;i++){s0[i]=U()<.5?1:-1;nk[i]=0;}
  for(int s=0;s<2000;s++)for(int i=0;i<N;i++)site(i);
  double om=2*M_PI/beta;
  for(int B=0;B<nb;B++){cd mw[NF]={0},mp[NF]={0};double vw[NF]={0},vp[NF]={0},mx[NF]={0},qa=0,tw=0,tp=0;
    for(int it=0;it<per;it++){for(int s=0;s<sweeps;s++)for(int i=0;i<N;i++)site(i);
#ifdef PMR_V37
      collective_changes+=v37_worldline(N,beta,J,h,G,s0,nk,kt,nxt());
#endif
      static ev e[MK];int q=0;for(int i=0;i<N;i++)for(int k=0;k<nk[i];k++){if(q>=MK-2)exit(2);e[q].t=kt[i][k];e[q++].i=i;}
      double t0=now();if(WORD){qsort(e,q,sizeof(ev),ecmp);int s[MN];memcpy(s,s0,sizeof s);
      static double E[MK],d[MK],a1[MK],a2[MK];double Em=-1e99;
      double en=0;for(int i=0;i<N;i++)en-=J*s[i]*s[(i+1)%N]+h*s[i];
      for(int k=0;k<=q;k++){E[k]=en;a1[k]=s[0];a2[k]=s[1];if(en>Em)Em=en;
        if(k<q){int i=e[k].i;en+=2*s[i]*(h+J*(s[(i+1)%N]+s[(i+N-1)%N]));s[i]=-s[i];}}
      for(int k=0;k<=q;k++)d[k]=beta*(Em-E[k]);
      double c=q>1?q:1,den=plain(q,d,c);qa+=q;      for(int f=0;f<NF;f++){double o1=beta*om*FR[f][0],o2=beta*om*FR[f][1];double w[4]={o1+o2,o1,o2,0};
        cd x=s0[2]*corner(q,d,w,c,a1,a2,beta)/den;mw[f]+=x;vw[f]+=creal(x*conj(x));if(cabs(x)>mx[f])mx[f]=cabs(x);}}else qa+=q;
      double t1=now();tw+=t1-t0;
      for(int f=0;f<NF;f++){cd F[2];for(int j=0;j<2;j++){double o=om*FR[f][j];cd a=0;double p=0;int sg=s0[j];
          for(int k=0;k<=nk[j];k++){double t=k<nk[j]?kt[j][k]:beta;a+=sg*(o==0?(cd)(t-p):(cexp(I*o*t)-cexp(I*o*p))/(I*o));p=t;sg=-sg;}F[j]=a;}
        cd x=s0[2]*F[0]*F[1];mp[f]+=x;vp[f]+=creal(x*conj(x));}
      tp+=now()-t1;}
    for(int f=0;f<NF;f++)printf("%d %d %.15g %.15g %.15g %.15g %.15g %.15g %.15g %.8g %.8g %.8g\n",B,f,creal(mw[f])/per,cimag(mw[f])/per,vw[f]/per,creal(mp[f])/per,cimag(mp[f])/per,vp[f]/per,mx[f],qa/per,tw/per,tp/per);
    fflush(stdout);}
#ifdef PMR_V37
  fprintf(stderr,"v37 changes %ld\n",collective_changes);
#endif
  return 0;}
static int direct(int nb,long per){          // H=-J sum ZZ - G sum X_j X_{j+1}, shifted so D>=0
  double Lam=G*N,om=2*M_PI/beta;
  for(int B=0;B<nb;B++){cd m[NF]={0};double z=0,v[NF]={0},mx=0;long nz=0;
    for(long it=0;it<per;it++){
      // numerator: q ~ Poisson(beta Lam), weak composition into 3 segments, both orderings of insertions 1,2
      for(int den=0;den<2;den++){
        int q=pois(beta*Lam),c1=0,c2=0;if(q>1000)exit(3);
        if(!den){int x=(int)(U()*(q+2)),y=(int)(U()*(q+1));if(y>=x)y++;if(x>y){int t=x;x=y;y=t;}c1=x;c2=y-1;}
        uint64_t s=nxt()&((N==64)?~0ULL:((1ULL<<N)-1)),st=s;int ord=U()<.5;   // ord: which of 1,2 acts first
        static double E[1100],d[1100],dum[1100];int lay[1100];int n=0;
        #define EN(x) ({int b=0;for(int i=0;i<N;i++)b+=(((x>>i)^(x>>((i+1)%N)))&1);2*J*b;})
        E[n]=EN(st);lay[n++]=0;int cur=0;
        for(int k=0;k<=q;k++){
          if(!den){if(k==c1){st^=ord?1:2;cur=1;E[n]=EN(st);lay[n++]=cur;}if(k==c2){st^=ord?2:1;cur=2;E[n]=EN(st);lay[n++]=cur;}}
          if(k<q){int j=(int)(U()*N);st^=(1ULL<<j)|(1ULL<<((j+1)%N));E[n]=EN(st);lay[n++]=cur;}}
        if(!den)st^=3;
        if(st!=s)continue;
        double Em=0;for(int k=0;k<n;k++)if(E[k]>Em)Em=E[k];for(int k=0;k<n;k++)d[k]=beta*(Em-E[k]);
        int Q=n-1;double c=Q>1?Q:1,sc=exp(lgamma(Q+1)-Q*log(c)-beta*Em);
        if(den){z+=plain(Q,d,c)*sc;continue;}
        nz++;
        for(int f=0;f<NF;f++){double o1=om*beta*FR[f][0],o2=om*beta*FR[f][1],w[3]={o1+o2,ord?o2:o1,0};
          // single chain with node-dependent imaginary part
          static cd V[1100];for(int k=0;k<n;k++)V[k]=0;V[0]=1;double dm=0;for(int k=0;k<n;k++)if(d[k]>dm)dm=d[k];
          double nr=dm+fabs(o1)+fabs(o2)+c;int T=(int)(nr+12*sqrt(nr)+40+Q);cd su=0;
          for(int j=1;j<=T;j++){for(int k=n-1;k>=0;k--)V[k]=(V[k]*(d[k]+I*w[lay[k]])+(k?c*V[k-1]:0))/j;su+=V[n-1];}
          cd x=beta*beta/2*2*su*sc;m[f]+=x;v[f]+=creal(x*conj(x));if(cabs(x)>mx)mx=cabs(x);}
      }}
    for(int f=0;f<NF;f++)printf("%d %d %.15g %.15g %.15g %.15g %.8g %.8g\n",B,f,creal(m[f])/per,cimag(m[f])/per,v[f]/per,z/per,mx,(double)nz/per);
    fflush(stdout);}
  return 0;}
int main(int c,char**a){ // mode N beta J h G batches per sweeps seed
  N=atoi(a[2]);beta=atof(a[3]);J=atof(a[4]);h=atof(a[5]);G=atof(a[6]);seed(strtoull(a[10],0,10));
  if(a[1][0]=='p')WORD=0;       // p: event-time estimator only
  return a[1][0]!='d'?thermal(atoi(a[7]),atoi(a[8]),atoi(a[9])):direct(atoi(a[7]),atol(a[8]));}
