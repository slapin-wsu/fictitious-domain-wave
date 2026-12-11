/*
 * wave_web.cpp: run-time-configurable copy of wave_2004.cpp for the web simulator.
 *
 * The numerical method is unchanged. Differences from wave_2004.cpp:
 *  - N, M, K, R, S, c and the starting pulse are read from the command line
 *    (they were compile-time constants), so arrays are allocated at start-up.
 *    Every array gets zero padding on both sides, because ConstrF1/ConstrF2 read
 *    v[-1]; in the original that read lands on the zero-filled array before v.
 *  - Snapshots phiNN.out are written every SaveEvery steps (and at the last step).
 *  - phi_out buffer enlarged: "phi1000.out" did not fit in 10 characters.
 *  - phiout is not closed a second time at the end.
 *
 * Usage: wave_web N K R S c pulseX pulseY pulseR saveEvery
 *   (M = N; obstacle radius = R/N; all arguments optional, defaults = paper settings)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

/* Counters */
int i;
int j;
int k;
int l;
int m;
int TimeStep;

/* Number of points */
/* Paper settings (Glowinski & Lapin, CMAM): h=1/100, dt=1/500,
   disc radius 2/5, 25 intervals on the obstacle boundary.
   Previous test values: N=M=49, K=249, R=19, S=13. */
/* Settings: were compile-time constants, now set from the command line in main() */
int N=100;
int M=100;
int K=500;
int R=40;  // Number of intervals in circle radius (R*h = 2/5)
int S=25;  // Number of intervals on curve
double const Pi=3.141592653589793;

double c=1.0;
double PulseX=0.5, PulseY=0.5, PulseR=0.25;  // starting cos^2 bump (original: 0.5, 0.5, 0.25)
int SaveEvery=1;                              // write phiNN.out every SaveEvery steps

int Size;
/* Steps */
double h1;
double h2;
double tau;
double ALength;

/* Unknowns (sizes as in wave_2004.cpp; allocated in AllocArrays) */
double *p1;      // (N+1)*M
double *p2;      // N*(M+1)
double *p1_old;  // (N+1)*M
double *p2_old;  // N*(M+1)
double *p;       // N*M
double *dp1;     // N*M  derivative dp1/dx1
double *dp2;     // N*M  derivative dp2/dx2
double *p_old;   // N*M
double *v;       // N*M
double *phi;     // N*M
double *ax;      // S+1
double *ay;      // S+1
double IntegralP;
double IntegralV;
double Energy;
double Sum;

int (*Bp)[3];          // [S][3]
double (*B_value)[3];  // [S][3]
int (*BTp)[3];         // [S][3]
double (*BT_value)[3]; // [S][3]
double *lambda;        // S
/* Coordinate variables */
double *xCord;   // N+1
double *yCord;   // M+1

/* Matrices */
double *M1a, *M1d, *M1c;   // (N+1)*M
double *M2a, *M2d, *M2c;   // N*(M+1)
double *Ma, *Md, *Mc;      // N*M-1, N*M, N*M-1

/* Right hand sides */
double *F1;      // (N+1)*M
double *F2;      // N*(M+1)
double *F3;      // N*M
double *F4;      // S

/* Zero-filled array with PAD zero elements on each side (see the note at the top). */
const int PAD=16;
template <class T> T* ZeroArray(long n){
  T* block=(T*)calloc(n+2*PAD, sizeof(T));
  if(!block){ printf("out of memory\n"); exit(2); }
  return block+PAD;
}

void AllocArrays(){
  p1=ZeroArray<double>((N+1)*M);     p2=ZeroArray<double>(N*(M+1));
  p1_old=ZeroArray<double>((N+1)*M); p2_old=ZeroArray<double>(N*(M+1));
  p=ZeroArray<double>(N*M);   dp1=ZeroArray<double>(N*M);  dp2=ZeroArray<double>(N*M);
  p_old=ZeroArray<double>(N*M); v=ZeroArray<double>(N*M);  phi=ZeroArray<double>(N*M);
  ax=ZeroArray<double>(S+1);  ay=ZeroArray<double>(S+1);
  Bp=(int(*)[3])ZeroArray<int>(S*3);   B_value=(double(*)[3])ZeroArray<double>(S*3);
  BTp=(int(*)[3])ZeroArray<int>(S*3);  BT_value=(double(*)[3])ZeroArray<double>(S*3);
  lambda=ZeroArray<double>(S);
  xCord=ZeroArray<double>(N+1);  yCord=ZeroArray<double>(M+1);
  M1a=ZeroArray<double>((N+1)*M); M1d=ZeroArray<double>((N+1)*M); M1c=ZeroArray<double>((N+1)*M);
  M2a=ZeroArray<double>(N*(M+1)); M2d=ZeroArray<double>(N*(M+1)); M2c=ZeroArray<double>(N*(M+1));
  Ma=ZeroArray<double>(N*M-1); Md=ZeroArray<double>(N*M); Mc=ZeroArray<double>(N*M-1);
  F1=ZeroArray<double>((N+1)*M); F2=ZeroArray<double>(N*(M+1));
  F3=ZeroArray<double>(N*M);     F4=ZeroArray<double>(S);
}

FILE *lst;
FILE *lstax;
FILE *lstay;
FILE *lstp;
FILE *lstp1;
FILE *lstp2;
FILE *lstp1ini;
FILE *lstp2ini;
FILE *lstv;
FILE *lstvini;
FILE *lstphi;
FILE *lstphini;
FILE *lstxcord;
FILE *lstycord;
FILE *lstxmid;
FILE *lstymid;
FILE *lstB;
FILE *lsttmp1;
FILE *lsttmp2;
FILE *lsttmp3;
FILE *lsttmp4;
FILE *lsttmp5;
FILE *lsttmp6;
FILE *lsttmp7;
FILE *lsttmp8;
FILE *lsttmp9;
FILE *lsttmp10;
FILE *lsttmp11;
FILE *lsttmp12;
FILE *lstenergy;

FILE *phiout;

char phi_out[32];

void Init();
void ConstrM1();
void ConstrM2();
void ConstrM();
void ConstrF1();
void ConstrF2();
void ConstrF3();
void P2ReOrder();
void P2ReOrderBack();
void VReOrder();
void VReOrderBack();
void SolveAb3(double *aa, double *ad, double *ac, double *f, double x[], int Size);
void SolveAb1(double *d, double *x, double *f, int Dim);
void MultAb(double *a, double *d, double *c, double *x, double *f, int n);
void MultAb1(double *Md, double *x, double *f, int size);
double sqr(double x);
void FindPts();
void DefTriang();
void ConstrB(int UpTriang, int a, int b, double ax,double ay, int n);
double Det(double a11,double a12,double a13,double a21,double a22,double 
a23,double a31,double a32,double a33);
void MultBTx(int (*BTp)[3], double (*BT_value)[3], double *x, double *f);
void MultBx(int (*Bp)[3], double (*B_value)[3],double *x, double *f);
void TransposeB(int (*Bp)[3], double (*B_value)[3], int (*BTp)[3], double (*BT_value)[3]);
void CGAlgorythm(double *F1, double *F2);
void ChangeSign(double *x, int Dim);
double ScalarProduct(double *x, double *y,int Dim);
void PrintVect(double *x,FILE *out, int Dim);
void PrintVect2D(double *x, FILE *out, int Dim1, int Dim2);
double seconds();

int main(int argc, char **argv){
  setvbuf(stdout, NULL, _IOLBF, 0);   /* one progress line at a time */
  if(argc>1) N=atoi(argv[1]);
  M=N;
  if(argc>2) K=atoi(argv[2]);
  if(argc>3) R=atoi(argv[3]);
  if(argc>4) S=atoi(argv[4]);
  if(argc>5) c=atof(argv[5]);
  if(argc>6) PulseX=atof(argv[6]);
  if(argc>7) PulseY=atof(argv[7]);
  if(argc>8) PulseR=atof(argv[8]);
  if(argc>9) SaveEvery=atoi(argv[9]);
  if(N<4 || K<2 || S<2 || R<1 || R>=N || SaveEvery<1){
    printf("bad settings: N=%d K=%d R=%d S=%d SaveEvery=%d\n", N, K, R, S, SaveEvery);
    return 1;
  }
  AllocArrays();

   
   
  lst=fopen("wave.out","w");
  lstax=fopen("ax.out","w");
  lstay=fopen("ay.out","w");
  lstp=fopen("p.out","w");
  lstp1=fopen("p1.out","w");
  lstp2=fopen("p2.out","w");
  lstv=fopen("v.out","w");
 lstp1ini=fopen("p1ini.out","w");
 lstp2ini=fopen("p2ini.out","w");
 lstvini=fopen("vini.out","w");
 lstphi=fopen("phi.out","w");
  lstphini=fopen("phini.out","w");
 lstxcord=fopen("x.out","w");
 lstycord=fopen("y.out","w");
 lstxmid=fopen("xmid.out","w");
 lstymid=fopen("ymid.out","w");
 lstB=fopen("B.out","w");
  lsttmp1=fopen("tmp1.out","w");
  lsttmp2=fopen("tmp2.out","w");
  lsttmp3=fopen("tmp3.out","w");
  lsttmp4=fopen("tmp4.out","w");
  lsttmp5=fopen("tmp5.out","w");
  lsttmp6=fopen("tmp6.out","w");
  lsttmp7=fopen("tmp7.out","w");
  lsttmp8=fopen("tmp8.out","w");
  lsttmp9=fopen("tmp9.out","w");
  lsttmp10=fopen("intp.out","w");
  lsttmp11=fopen("intv.out","w");
  lsttmp12=fopen("en_div.out","w");
  lstenergy=fopen("energy.out","w");

  double tempsec=seconds();
   
  Init();
 
  FindPts();
 
  PrintVect(xCord, lstxcord, N);
  PrintVect(yCord,lstycord,M);
  for(i=1; i<=N; i++){
    fprintf(lstxmid,"%f \n",(xCord[i-1]+xCord[i])/2);
  }
  for(j=1; j<=M; j++){
    fprintf(lstymid,"%f \n",(yCord[j-1]+yCord[j])/2);
  }

  PrintVect2D(p1,lstp1ini,N,M-1);
  PrintVect2D(p2,lstp2ini,N-1,M);
  PrintVect2D(v,lstvini,N-1,M-1);
  
   
    for(j=0; j<=M-1; j++){
     for(i=0; i<=N-1; i++){
       l=j*(N)+i;
      fprintf(lstphini,"%f ",phi[l]);
    }
    fprintf(lstphini, "\n");
   } 

  ConstrM1();
 
  ConstrM2();

  ConstrM();
  
  for (TimeStep=0; TimeStep<=K; TimeStep++) {
  
  printf( " time step %d \n",TimeStep );
  
  ConstrF1();
 
 
  Size=(N+1)*M-1;
  
  for(j=0;j<=M-1;j++){
    for(i=0;i<=N;i++){
      l=j*(N+1)+i;
      p1_old[l]=p1[l];
    }
  }    
  SolveAb3(M1a,M1d,M1c,F1,p1,Size);


  P2ReOrderBack();
  VReOrderBack();
  
  
  ConstrF2();
 
  Size=(M+1)*N-1;
 
  for(j=0;j<=M;j++){
    for(i=0;i<=N-1;i++){
      l=j*N+i;
      p2_old[l]=p2[l];
    }
  }    
 
  SolveAb3(M2a,M2d,M2c,F2,p2,Size);
 
  P2ReOrder();
  VReOrder();
  
  ConstrF3();

  Size=N*M;
//  SolveAb1(Md,v,F3,Size);
   
  DefTriang();
  TransposeB(Bp,B_value,BTp,BT_value);
  
  for(k=0;k<=S-1;k++){
    F4[k]=0;
  }

  CGAlgorythm(F3,F4);

/* phi numerical integration */
  for(j=0; j<=M-1; j++){
    for(i=0; i<=N-1; i++){
      l=j*(N)+i;
      if(k==0 || k==K) phi[l]=phi[l]+0.5*v[l]*tau;
      else phi[l]=phi[l]+v[l]*tau;
    }
   } 

/* calculating average p on the cell*/
/*  for(j=0; j<M; j++){
    for(i=0;i<N;i++){
    l=j*(N+1)+i;
    m=j*N+i;
    p[m]=0.25*(p1[l]+p1[l+1]+p2[m]+p2[m+N]);
    }
  }

*/
   IntegralP=0;
   for(j=0; j<M; j++){
    for(i=1;i<N;i++){
     l=j*(N+1)+i;
      IntegralP=IntegralP+h1*h2*sqr(p1[l]);
     }
     IntegralP=IntegralP+0.5*h1*h2*sqr(p1[j*(N+1)])+0.5*h1*h2*sqr(p1[j*(N+1)+N]);
    }
    
   for(j=1; j<M; j++){
    for(i=0;i<N;i++){
     m=j*(N)+i;
      IntegralP=IntegralP+h1*h2*sqr(p2[m]);
     }
   } 
   for(i=0;i<N;i++){
    IntegralP=IntegralP+0.5*h1*h2*sqr(p2[i])+0.5*h1*h2*sqr(p2[N*M+i]);      
   } 
 /* calculating average p_old on the cell*/
/*  for(j=0; j<M; j++){
    for(i=0;i<N;i++){
    l=j*(N+1)+i;
    m=j*N+i;
    p_old[m]=0.25*(p1_old[l]+p1_old[l+1]+p2_old[m]+p2_old[m+N]);
    }
  }
*/

 /*calculating average p=p+p_old/2*/
 
/*  for(j=0; j<M-1; j++){
    for(i=0;i<N-1;i++){
     m=j*N+i;
     p[m]=0.5*(p[m]+p_old[m]);
    }
  }
*/
/* IntegralP=0;
  for(j=0;j<=M-1;j++){
    for (i=0; i<=N-1; i++){
      l=j*N+i;
      IntegralP=IntegralP+h1*h2*sqr(p[l]);
    }
  }
*/
/* calculatin integral of p  over the Omega*/
/*  IntegralP=0;
  Sum=0;
  for(j=0; j<=M-1; j++){
    for(i=1; i<= N-2; i++){
      l=j*N+i;
      Sum=Sum+h1*sqr(p[l]);
    }
  Sum=Sum+0.5*h1*(sqr(p[j*N])+sqr(p[j*N+N-1]));
  if(j==0 || j==M-1)   IntegralP=IntegralP+0.5*h2*Sum;
  else IntegralP=IntegralP+h2*Sum;
  }*/
  
  fprintf(lsttmp10,"%f \n", 0.5*IntegralP);
  
/* calculatin integral of v  over the Omega*/
/*  IntegralV=0;
  Sum=0;
  for(j=0; j<=M-1; j++){
    for(i=1; i<= N-2; i++){
      l=j*N+i;
      Sum=Sum+h1*sqr(v[l]);
    }
  Sum=Sum+0.5*h1*(sqr(v[j*N])+sqr(v[j*N+N-1]));
  if(j==0 || j==M-1)   IntegralV=IntegralV+0.5*h2*Sum;
  else IntegralV=IntegralV+h2*Sum;
  }*/

  IntegralV=0;
  for(j=0;j<=M-1;j++){
    for (i=0; i<=N-1; i++){
      l=j*N+i;
      IntegralV=IntegralV+h1*h2*sqr(v[l]);
    }
  }
  
  fprintf(lsttmp11,"%f \n", 0.5*IntegralV);

  for(j=0;j<M;j++){
    for(i=0;i<N;i++){
      l=j*(N+1)+i;
      m=j*N+i;
      dp1[m]=(1.0/h1)*(p1[l+1]-p1[l]);
      dp2[m]=(1.0/h2)*(p2[m+N]-p2[m]);
    }
  }
  
  Energy=0;
     
  for(j=0;j<M;j++){
    for(i=0;i<N;i++){
      m=j*N+i; 
      Energy=Energy+h1*h2*(dp1[m]+dp2[m])*v[m];
    }
  }
  fprintf(lsttmp12,"%f \n", tau*Energy);
  Energy=0.5*IntegralV+0.5*IntegralP-tau*Energy;
        
  fprintf(lstenergy,"%f \n", Energy);

  if(TimeStep<=99){
    sprintf(phi_out,"phi0%d.out",TimeStep);}
   else {
    sprintf(phi_out,"phi%d.out",TimeStep);
   } 
    if (TimeStep % SaveEvery == 0 || TimeStep == K) {
      phiout=fopen(phi_out,"w");
      PrintVect2D(phi,phiout,N-1,M-1);
      fclose(phiout);  // close each snapshot; leaving them open crashed the run at ~step 222
      phiout=NULL;
    }
//  }


  if (TimeStep==499){ 
    j=M-1;
    for(i=0; i<=N-1; i++){
      l=j*(N)+i;
      j=j-1;  
     fprintf(lstphi,"%f ",phi[l]);
   }
  }
  if (TimeStep==19){ 
    PrintVect2D(phi,lsttmp1,N-1,M-1); 
  }

  if (TimeStep==49){ 
    j=M-1;
    for(i=0; i<=N-1; i++){
      l=j*(N)+i;
      j=j-1;  
    // fprintf(lsttmp2,"%f ",phi[l]); // stores diagonal cross section
    }
    PrintVect2D(phi,lsttmp2,N-1,M-1); 
  }
 
  if (TimeStep==89){ 
    PrintVect2D(phi,lsttmp3,N-1,M-1); 
  }

  if (TimeStep==129){ 
    j=M-1;
    for(i=0; i<=N-1; i++){
      l=j*(N)+i;
      j=j-1;  
    // fprintf(lsttmp4,"%f ",phi[l]); // stores diagonal cross section
    }
    PrintVect2D(phi,lsttmp4,N-1,M-1); 
  }

  if (TimeStep==149){ 
    PrintVect2D(phi,lsttmp5,N-1,M-1); 
  }

  if (TimeStep==189){
    j=M-1;
    for(i=0; i<=N-1; i++){
      l=j*(N)+i;
      j=j-1;  
  //  fprintf(lsttmp6,"%f ",phi[l]); // stores diagonal cross section
   }
   PrintVect2D(phi,lsttmp6,N-1,M-1); 
  }
  
  if (TimeStep==239){ 
    PrintVect2D(phi,lsttmp7,N-1,M-1); 
  }

  if (TimeStep==299){
    j=M-1;
    for(i=0; i<=N-1; i++){
      l=j*(N)+i;
      j=j-1;  
  //  fprintf(lsttmp8,"%f ",phi[l]); // stores diagonal cross section
    }
    PrintVect2D(phi,lsttmp8,N-1,M-1); 
  }

  if (TimeStep==349){ 
    PrintVect2D(phi,lsttmp9,N-1,M-1); 
  }

  
 } // end of loop

  printf("Time= %f \n", seconds()-tempsec);

  for(k=0;k<=S-1;k++) fprintf(lstax, "%f ", ax[k]);
  for(k=0;k<=S-1;k++) fprintf(lstay, "%f ", ay[k]);
  
 // PrintVect2D(p,lstp,N-1,M-1);
  PrintVect2D(p1,lstp1,N,M-1);
  PrintVect2D(p2,lstp2,N-1,M);
  PrintVect2D(v,lstv,N-1,M-1);

 /*for(j=0; j<=M-1; j++){
    for(i=0; i<=N-1; i++){
      l=j*(N)+i;
      fprintf(lstphi,"%f ",phi[l]);
    }
    fprintf(lstphi, "\n");
  } */
  
  
 
  fclose(lst);
  fclose(lstax);
  fclose(lstay);
  fclose(lstp1);
  fclose(lstp2);
  fclose(lstp);
  fclose(lstp1ini);
  fclose(lstp2ini);
  fclose(lstvini);
  fclose(lstphi);
  fclose(lstphini);
  fclose(lstxcord);
  fclose(lstycord);
  fclose(lstxmid);
  fclose(lstymid);
  fclose(lstB);
  fclose(lsttmp1);
  fclose(lsttmp2);
  fclose(lsttmp3);
  fclose(lsttmp4);
  fclose(lsttmp5);
  fclose(lsttmp6);
  fclose(lsttmp7);
  fclose(lsttmp8);
  fclose(lsttmp9);
  fclose(lsttmp10);
  fclose(lsttmp11);
  fclose(lsttmp12);
  fclose(lstenergy);
  
  if(phiout) fclose(phiout);
  
  return 0; 

}


void Init(){

double func1[(N+1)*(M+1)], func2[(N+1)*(M+1)];
double r[(N+1)*(M+1)];
double phini[(N+1)*(M+1)];
double midrv[M*(N+1)];
double midrh[(M+1)*N];
double const Pi=3.1415926535897;
double phi0, phi1;

  h1=1.0/N;   fprintf(lst, "h1= %f, N=%d \n", h1,N);
  h2=1.0/M;   fprintf(lst, "h2= %f, M=%d \n", h2,M);
  tau=1.0/K;  fprintf(lst, "tau= %f, K=%d \n", tau,K);
  
  xCord[0]=0;
  
  for(i=1; i<=N; i++){ 
    xCord[i]=xCord[i-1]+h1; // fprintf(lst, "xCord[%d]= %f \n", i,xCord[i]);
  }
  
  yCord[0]=0;
  
  for(j=1; j<=M; j++){
    yCord[j]=yCord[j-1]+h2; // fprintf(lst, "yCord[%d]= %f \n", j,yCord[j]);
  }
  for (j=0; j<=M; j++){
    for (i=0; i<=N; i++){
      l=j*(N+1)+i;
      r[l]=sqrt(sqr(xCord[i]-PulseX)+ sqr(yCord[j]-PulseY));  //fprintf(lst, "r[%d]= %f \n", l,r[l]);
    }
  }

  
  for(l=0; l<=(N+1)*(M+1)-1; l++){
    if (r[l]<=PulseR) {
      phini[l]=sqr(cos(Pi*r[l]/(2*PulseR)));
      }
     else phini[l]=0;
   //  fprintf(lst, "phi[%d]= %f \n", l,phi[l]);
  }

   PrintVect2D(phini,lstphini,N,M);

  for(j=0; j<=M-1; j++){
    for(i=0; i<=N-1; i++){
      l=j*(N+1)+i;
      phi0=(phini[l]+phini[l+N+1])/2;
      phi1=(phini[l+1]+phini[l+N+2])/2;
      p1[l]=(phi1-phi0)/h1;  //  fprintf(lst, "p1ini[%d]= %f \n", l,p1[l]);
    }
  }    
  
  
  
  for(j=0; j<=M-1; j++){
    for(i=0; i<=N-1; i++){
      l=j*N+i;
      m=j*(N+1)+i;
      phi0=(phini[m]+phini[m+1])/2;
      phi1=(phini[m+N+1]+phini[m+N+2])/2;
      p2[l]=(phi1-phi0)/h2; // fprintf(lst, "p2ini[%d]= %f \n", l,p2[l]);
    }
  }    
  
         
  for (j=0; j<=M-1; j++){
    for(i=0; i<=N-1; i++){
      l=j*N+i;
      m=j*(N+1)+i;
      v[l]=0.5*tau*sqr(c)*((p1[m+1]-p1[m])/h1+(p2[l+N]-p2[l])/h2); // fprintf(lst, "vini[%d]= %f \n", l,v[l]);
    }
  }   

 for (j=0; j<=M-1; j++){
   for(i=0; i<=N-1; i++){
     l=j*N+i;
     m=j*(N+1)+i;
     phi[l]=0.25*(phini[m+1]+phini[m]+phini[m+N+1]+phini[m+N+2]);
   }
 }
 
  
}

/*end of Init */



void ConstrM1(){
  
  for (l=0; l<=(N+1)*M-1; l++){
    M1a[l]=0;   
  }  
  
  for (j=0; j<=M-1; j++){
    for (i=1; i<=N; i++){
      l=j*(N+1)+i;
      M1a[l]=h1*h2/6/tau;    
    //  fprintf(lst, "M1a[%d]= %f \n", l,M1a[l]);
    }  
  }  
  
  for(l=0; l<=(N+1)*M-1; l++){
    M1d[l]=2*h1*h2/3/tau;
  }
  
  for(j=0; j<=M-1; j++){
    l=j*(N+1);
    M1d[l]=M1d[l]+c*h2/2;  //  fprintf(lst, "M1d[%d]= %f \n", l,M1d[l]);
   
    l=j*(N+1)+N;
    M1d[l]=M1d[l]+c*h2/2;  //  fprintf(lst, "M1d[%d]= %f \n", l,M1d[l]);
     
  }
  
  for(l=0; l<=(N+1)*M-1; l++){
    M1c[l]=0;        ;
  }
  
  for(j=0; j<=M-1; j++){
    for(i=0; i<=N-1; i++){
      l=j*(N+1)+i;
      M1c[l]=h1*h2/6/tau;   
    //  fprintf(lst, "M1c[%d]= %f \n", l,M1c[l]);
    }  
  }

}

/* end ConstrM1 */

void ConstrM2(){

  for(l=0;l<=(M+1)*N-1;l++){
    M2a[l]=0;      
  }
  
  for (i=0; i<=N-1; i++){
    for (j=1; j<=M; j++){
      l=i*(M+1)+j;
      M2a[l]=h1*h2/6*(1/tau); // fprintf(lst, "M2a[%d]= %f \n", l,M2a[l]);
    }
  }
      
  for (l=1;l<=(M+1)*N-1;l++){
    M2c[l]=0;      
  }
  
  for(i=0; i<=N-1;i++){
    for(j=0;j<=M-1; j++){
      l=i*(M+1)+j;
      M2c[l]=h1*h2/6*(1/tau); //  fprintf(lst, "M2c[%d]= %f \n", l,M2c[l]);
    }
  }    
  
  for(l=0;l<=(M+1)*N-1;l++){
    M2d[l]=2*h1*h2/3/tau;
  }
  for(i=0;i<=N-1;i++){
    l=i*(M+1);
    M2d[l]=M2d[l]+c*h1/2;    //  fprintf(lst, "M2d[%d]= %f \n", l,M2d[l]);
    l=i*(M+1)+M;
    M2d[l]=M2d[l]+c*h1/2;   //   fprintf(lst, "M2d[%d]= %f \n", l,M2d[l]);
  }
}

void ConstrM(){
double h=h1;
  for(l=0;l<=(N)*(M)-1;l++){
    Md[l]=h1*h2/tau;      //   fprintf(lst, "Md[%d]= %f \n", l,Md[l]);
  }
}

void ConstrF1(){

  for(j=0; j<=M-1; j++){
    for(i=1;i<=N-1; i++){
    l=j*(N+1)+i;
    F1[l]=h1*h2/6*(p1[l-1]+4*p1[l]+p1[l+1])*(1/tau);  
    }
  }
  for(j=0; j<=M-1; j++){
    l=j*(N+1);
    F1[l]=h1*h2/6*(4*p1[l]+p1[l+1])*(1/tau)-c*h2/2*p1[l];  
   
    l=j*(N+1)+N;
    F1[l]=h1*h2/6*(4*p1[l]+p1[l-1])*(1/tau)-c*h2/2*p1[l]; 
    
   }
   
   for(j=0; j<=M-1; j++){
     for(i=0; i<=N-1; i++){
       l=j*(N+1)+i;
       m=j*N+i;
       F1[l]=F1[l]-h2*(v[m-1]-v[m]);
     }
   }
   
   for(j=0; j<=M-1; j++){
     l=j*(N+1);
     m=j*N;
     F1[l]=F1[l]+h2*v[m];
   }          
   
   
   for(j=0; j<=M-1; j++){
     l=j*(N+1)+N;
     m=j*N+N;
     F1[l]=F1[l]-h2*v[m-1];
   }          
       
}


void ConstrF2(){

  for(i=0; i<=N-1; i++){
    for(j=1;j<=M-1; j++){
      l=i*(M+1)+j;
      F2[l]=h1*h2/6*(p2[l-1]+4*p2[l]+p2[l+1])*(1/tau);
    }
  }    
  for(i=0; i<=N-1; i++){
    l=i*(M+1);
    F2[l]=h1*h2/6*(4*p2[l]+p2[l+1])*(1/tau)-c*h1/2*p2[l];
    l=i*(M+1)+M;
    F2[l]=h1*h2/6*(4*p2[l]+p2[l-1])*(1/tau)-c*h1/2*p2[l];
  }
  
  for(i=0; i<=N-1; i++){
    for(j=0; j<=M-1; j++){
      l=i*(M+1)+j;
      m=i*M+j;
      F2[l]=F2[l]-h1*(v[m-1]-v[m]);
    }
  }      
  
  for(i=0; i<=N-1; i++){
    l=i*(M+1);
    m=i*M;
    F2[l]=F2[l]+h1*v[m];
  }
  
  for(i=0; i<=N-1; i++){
    l=i*(M+1)+M;
    m=i*M+M;
    F2[l]=F2[l]-h1*v[m-1];
  }
    
}


void ConstrF3(){

  for(j=0; j<=M-1; j++){
    for(i=0; i<=N-1; i++){
      l=j*N+i;
      F3[l]=v[l]*h1*h2*(1/tau);
    }
  }

  
  for(j=0; j<=M-1; j++){
    for(i=1; i<=N; i++){
      l=j*(N+1)+i;
      m=j*N+i;
      F3[m-1]=F3[m-1]+sqr(c)*h2*(p1[l]-p1[l-1]);
    }
  }  
  
   
  
  for(j=1; j<=M; j++){
    for(i=0; i<=N-1; i++){
      l=j*N+i;
      F3[l-N]=F3[l-N]+h1*sqr(c)*(p2[l]-p2[l-N]);
     }
   } 
  
}

/* End of ConstrF3 */          


/* Reorder p2 from vertical to horizontal enumeration */     
void P2ReOrder(){
  double temp[(M+1)*N];
  int i,j,l;
  
  for(i=0; i<=N-1; i++){
    for(j=0; j<=M; j++){
      temp[j*N+i]=p2[i*(M+1)+j];
    }
  }
  for(l=0; l<=(M+1)*N-1; l++){
    p2[l]=temp[l];
  }
  
}

/* Reorder back from horizontal to vertical enumeration */
 void P2ReOrderBack(){
   double temp[(M+1)*N];
   int i,j,l;
   
   for(i=0; i<=N-1; i++){
     for(j=0; j<=M; j++){
       temp[i*(M+1)+j]=p2[j*N+i];
     }
   }
   
   for(l=0; l<=(M+1)*N-1; l++){
     p2[l]=temp[l];
   }
   
   
 }
 
 void VReOrder(){
   double temp[M*N];
   int i,j,l;
   
   for(i=0; i<=N-1; i++){
     for(j=0; j<=M-1; j++){
       temp[j*N+i]=v[i*M+j];
     }
   }
   
   for(l=0; l<=M*N-1; l++){
     v[l]=temp[l];
   }
   
 }
 
 void VReOrderBack(){
   double temp[M*N];
   int i,j,l;
   
   for(i=0; i<=N-1; i++){
     for(j=0; j<=M-1; j++){
       temp[j*N+i]=v[i*M+j];
     }
   }
   
   for(l=0; l<=M*N-1; l++){
     v[l]=temp[l];
   }
   
 }              
       
 
              
    

/* ++++ Sweep method for solving Ax=f if A-tridiagonal +++++*/
void SolveAb3(double *aa, double *ad, double *ac, double *f, double x[], int Size){
double *a=new double[Size+1];
double *b=new double[Size+1];
double *c=new double[Size+1];
double *alpha=new double[Size+1];
double *beta=new double[Size+1];
double *gamma=new double[Size+1];
int i;

    
  for (i=0;i<=Size-1;i++){
    b[i]=ad[i];
    a[i+1]=aa[i+1];
    c[i]=ac[i];
  }

  b[Size]=ad[Size];
  gamma[0]=b[0];
  beta[0]=f[0]/gamma[0];
  alpha[0]=-c[0]/gamma[0];

  for (i=1;i<=Size-1;i++){
    gamma[i]=b[i]+a[i]*alpha[i-1];
    beta[i]=(f[i]-a[i]*beta[i-1])/gamma[i];
    alpha[i]=-c[i]/gamma[i]; 
  }

  gamma[Size]=b[Size]+a[Size]*alpha[Size-1];
  beta[Size]=(f[Size]-a[Size]*beta[Size-1])/gamma[Size];
   
  x[Size]=beta[Size];

  for (i=Size-1;i>=0;i--){
    x[i]=alpha[i]*x[i+1]+beta[i];
  }
  
  delete []a;
  delete []b;
  delete []c;
  delete []alpha;
  delete []beta;
  delete []gamma;
  a=0;
  b=0;
  c=0;
  alpha=0;
  beta=0;
  gamma=0;
 } 

/* Solver for diagonal matrix A */
void SolveAb1(double *d, double *x, double *f, int Dim){
  int l;
  for(l=0;l<=Dim-1; l++){
    x[l]=f[l]/d[l];
  }  
 } 

 
/* ++++ Multiplication tridiagonal A by x ++++ */; 
void MultAb(double *a, double *d, double *c, double *x, double *f, int n){
  int i;
  for (i=1; i<=n-1; i++){
    f[i]=a[i]*x[i-1]+d[i]*x[i]+c[i]*x[i+1];
  }
  f[0]=d[0]*x[0]+c[0]*x[1];
  f[n]=a[n]*x[n-1]+d[n]*x[n];
}

void MultAb1(double *Md, double *x, double *f, int size){
  int i;
  for(i=0;i<=size-1; i++){
    f[i]=Md[i]*x[i];
  }
}

double sqr(double x){
  return x*x;
}  

/* +++ Determine coordinates of the points on the curve +++ */
void FindPts(){
  double Theta[S];
  int k;
  Theta[0]=Pi/(4*S);   fprintf(lst, "Theta[%d]= %f \n", 0,Theta[0]);
  for(k=1; k<=S-1; k++){
    Theta[k]=Theta[k-1]+Pi/(2*S);  fprintf(lst, "Theta[%d]= %f \n", 
k,Theta[k]);
  }
  for(k=0; k<=S-1; k++){
    ax[k]=xCord[N]-R*h2*cos(Theta[k]);      fprintf(lst, "ax[%d]= %f \n", 
k,ax[k]);
    ay[k]=yCord[0]+R*h2*sin(Theta[k]);      fprintf(lst, "ay[%d]= %f \n", 
k,ay[k]);
  }

  ALength=Pi/(2*S)*R*h2;          fprintf(lst, "ALength= %f \n", ALength);
}

/* +++ Determine to which triangle each point belongs +++ */
void DefTriang(){
  double alpha, beta;
  int a,b;
  double X,Y;
  int k;

  for(k=0; k<=S-1; k++){
    alpha=(ax[k]-h1/2)/h1;     fprintf(lst, "alpha= %f \n",alpha);
    beta=(ay[k]-h2/2)/h2;      fprintf(lst, "beta= %f \n",beta);
    a=floor(alpha);        fprintf(lst, "a= %d \n",a);
    b=floor(beta);          fprintf(lst, "b= %d \n",b);
    X=(xCord[a]+xCord[a+1])/2;
    Y=(yCord[b]+yCord[b+1])/2;
    if (ay[k]>Y+(h2-h2/h1*(ax[k]-X))){
    ConstrB(1,a,b,ax[k],ay[k],k);  fprintf(lst, "upper triang %d \n",k);
    }
    else {
      ConstrB(0,a,b,ax[k],ay[k],k);
    }
  }
}

/* +++ Build matrix B +++*/
void ConstrB(int UpTriang, int a, int b, double ax,double ay, int n){
  double Delta,Delta1,Delta2,Delta3;
  double L1, L2, L3;
  int l;
  double x,y;

  x=xCord[a]+h1/2;
  y=yCord[b]+h2/2;
  if (UpTriang) {
    Delta1=Det(1,ax,ay,1,x+h1,y,1,x+h1,y+h2);
    Delta2=Det(1,x,y+h2,1,ax,ay,1,x+h1,y+h2);
    Delta3=Det(1,x,y+h2,1,x+h1,y,1,ax,ay);
    Delta=Det(1,x,y+h2,1,x+h1,y,1,x+h1,y+h2);
    L1=Delta1/Delta;
    L2=Delta2/Delta;
    L3=Delta3/Delta;
    l=b*N+a;
    Bp[n][0]=l+1;
    Bp[n][1]=l+N;
    Bp[n][2]=l+N+1;
    B_value[n][0]=L2*ALength;
    B_value[n][1]=L1*ALength;
    B_value[n][2]=L3*ALength;

  }
  else {
    Delta1=Det(1,ax,ay,1,x+h1,y,1,x,y+h2);
    Delta2=Det(1,x,y,1,ax,ay,1,x,y+h2);
    Delta3=Det(1,x,y,1,x+h1,y,1,ax,ay);
    Delta=Det(1,x,y,1,x+h1,y,1,x,y+h2);
    L1=Delta1/Delta;
    L2=Delta2/Delta;
    L3=Delta3/Delta;
    l=b*N+a;
    Bp[n][0]=l;
    Bp[n][1]=l+1;
    Bp[n][2]=l+N;
    B_value[n][0]=L1*ALength;
    B_value[n][1]=L2*ALength;
    B_value[n][2]=L3*ALength;
  }
}

/* +++ Calculation of determinant of square 3x3 matrix +++*/
double Det(double a11,double a12,double a13,double a21,double a22,double 
a23,double a31,double a32,double a33){
  double temp;
  temp=0.5*(a11*a22*a33+
            a21*a32*a13+
            a12*a23*a31-
            a13*a22*a31-
            a23*a32*a11-
            a12*a21*a33);
  return temp;
}

/* +++ Multiplication matrix B by vector x, B stored in special row format +++*/
void MultBx(int (*Bp)[3], double (*B_value)[3],double *x, double *f){
  int i,k,l;
  double sum;
  
    
  for(l=0; l<=N*M-1; l++){
    sum=0;
    for(k=0; k<=S-1; k++){
      for (i=0; i<=2; i++){
        if (Bp[k][i]==l) {
          sum=sum+B_value[k][i]*x[k];
        }
      }
    }
    f[l]=sum;
  } 
}

/* +++ Multiplication matrix BT by vector x, BT stored in special row format +++*/
void MultBTx(int (*BTp)[3], double (*BT_value)[3],double *x, double *f){
  int i,k,l;
  double sum;

  for(k=0; k<=S-1; k++){
    sum=0;
    for(l=0; l<=N*M-1; l++){
      for (i=0; i<=2; i++){
        if (BTp[k][i]==l) {
          sum=sum+BT_value[k][i]*x[l];
        }
      }
    }
    f[k]=sum;
  }
}

/* +++ Transpose B, B and BT stored in special row format +++ */
void TransposeB(int (*Bp)[3], double (*B_value)[3], int (*BTp)[3], double (*BT_value)[3]){
  int k,i;
  for(k=0; k<=S-1; k++){
    for (i=0; i<=2; i++){
      BTp[k][i]=Bp[k][i];
      BT_value[k][i]=B_value[k][i];
    }
  }
}

/* +++ Conjugate Gradient Algorithm for solving problem for v +++ */
void CGAlgorythm(double *F1, double *F2){
  const double eps=1E-20;
  int l,k, Iterstep;
  double vbar[N*M];
  double wvect[S];
  double gvect[S];
  double gvectbar[S];
  double gvectmSP;
  double gvect0SP;
  double rho, gamma, numer, denom;
  double RHS[N*M];
    for (k=0; k<=S-1; k++){
      lambda[k]=2;}
    MultBx(Bp, B_value, lambda, RHS);
    for(l=0; l<=N*M-1; l++){
      RHS[l]=F1[l]-RHS[l];}
    SolveAb1(Md,v,RHS,N*M);
    MultBTx(BTp,BT_value,v, gvect);
    for(k=0;k<=S-1;k++){
      gvect[k]=F2[k]-gvect[k];
      wvect[k]=gvect[k];}
    gvect0SP=ScalarProduct(gvect,gvect,S);
    
    for(Iterstep=1; Iterstep<=200; Iterstep++){
      
      MultBx(Bp,B_value,wvect,RHS);
      SolveAb1(Md,vbar,RHS,N*M);
      MultBTx(BTp,BT_value,vbar,gvectbar);
      numer=ScalarProduct(gvect,gvect,S);
      denom=ScalarProduct(gvectbar,wvect,S); 
      rho=numer/denom;
      for(k=0;k<=S-1;k++){
        lambda[k]=lambda[k]-rho*wvect[k];}
      for(l=0; l<=N*M-1; l++){
        v[l]=v[l]+rho*vbar[l];}
      gvectmSP=ScalarProduct(gvect,gvect,S);
      for(k=0; k<=S-1; k++){
        gvect[k]=gvect[k]-rho*gvectbar[k];}
      numer=ScalarProduct(gvect, gvect, S);
      denom=gvect0SP;
   //   printf("breakcond=%f \n",numer/denom);
      if((numer/denom) <= eps) break;
      denom=gvectmSP;
      gamma=numer/denom;
      for(k=0; k<=S-1; k++){
        wvect[k]=gvect[k]+gamma*wvect[k];}
      }// end of loop
      
       printf("Number of CGA steps= %d \n", Iterstep);
       printf("\n");         
      
      
    } //end of CGA       

void ChangeSign(double *x, int Dim){
  int i;
  for(i=0;i<=Dim;i++){
    x[i]=-x[i];
  }
}

double ScalarProduct(double *x, double *y,int Dim){
  int i;
  double sum=0;
  for(i=0;i<=Dim-1;i++){
    sum=sum+x[i]*y[i];
  }
  return sum;
}

void PrintVect(double *x,FILE *out, int Dim){
  int i;
  for(i=0; i<=Dim; i++){
    fprintf(out,"%f \n", x[i]);
  }
}    

void PrintVect2D(double *x, FILE *out, int Dim1, int Dim2){
  int i,j,l;
  
  for(j=0;j<=Dim2;j++){
    for(i=0;i<=Dim1;i++){
      l=j*(Dim1+1)+i;
      fprintf(out,"%f ",x[l]);
    }
    fprintf(out,"\n");
  }
}      
/* computational time mesuared in  seconds */

double seconds() {
  return (double)clock() / CLOCKS_PER_SEC;
}













