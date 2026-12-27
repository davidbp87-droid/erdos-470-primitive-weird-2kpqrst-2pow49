// census470.c -- Complete census of primitive weird numbers of the form
//   n = 2^k * p * q * r * s * t,  k>=1, p<q<r<s odd primes, n <= X.
// Erdős problem #470 (partial finite result; OEIS A258885 subform).
//
// Method (see README.md in the package for the completeness argument):
//  * If n is primitive weird, every proper divisor is deficient; in
//    particular m = n/t = 2^k p q r s is deficient and n is abundant.
//  * Enumerate (k,p,q,r,s) with m deficient; t is then bounded exactly by
//    Delta(n) = sigma(m) - t*def(m) > 0  and  t <= X/m.
//  * Abundant candidates are certified semiperfect by greedy / randomized
//    greedy subset-sum for Delta (a heuristic certificate: success proves
//    semiperfect).  Every candidate not certified that way is decided by
//    an EXACT subset-sum test (bitset DP or meet-in-the-middle).
//  * A candidate is output iff Delta>0, Delta is not a subset sum of the
//    divisors of n (exact test), and all maximal proper divisors are
//    deficient (hence all proper divisors deficient, so n is primitive).
//
// Usage: ./census470 X [terms_outfile]
// Deterministic: fixed RNG seed.  Progress lines go to stdout.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

typedef long long i64;
typedef unsigned long long u64;

static int *primes; static int nprimes;
static void sieve(int N){
  char *comp = calloc(N+1,1);
  primes = malloc((N/10+100)*sizeof(int)); nprimes=0;
  for(int i=2;i<=N;i++) if(!comp[i]){ primes[nprimes++]=i;
    if((i64)i*i<=N) for(i64 j=(i64)i*i;j<=N;j+=i) comp[j]=1; }
  free(comp);
}
static int prime_index_gt(int v){ // first index with primes[idx] > v
  int lo=0, hi=nprimes;
  while(lo<hi){ int mid=(lo+hi)/2; if(primes[mid]<=v) lo=mid+1; else hi=mid; }
  return lo;
}

static u64 rng_state = 88172645463325252ULL;
static inline u64 rng_next(void){
  u64 x=rng_state; x^=x<<13; x^=x>>7; x^=x<<17; rng_state=x; return x;
}

// divisors of n=2^k p q r s, sorted ascending; returns count
static int cmp_i64_fwd(const void *a,const void *b){ i64 x=*(const i64*)a,y=*(const i64*)b; return (x>y)-(x<y); }
static int divisors_of(int k,int p,int q,int r,int s,int t,i64 *divs){
  int odd[5]={p,q,r,s,t}; i64 base[32]; int nb=0;
  for(int mask=0;mask<32;mask++){ i64 d=1;
    for(int i=0;i<5;i++) if(mask>>i&1) d*=odd[i];
    base[nb++]=d; }
  for(int i=1;i<nb;i++){ i64 v=base[i]; int j=i-1;
    while(j>=0 && base[j]>v){ base[j+1]=base[j]; j--; } base[j+1]=v; }
  // merge the k+1 sorted lists base*2^e
  int idx[64]={0}; int nd=0;
  for(int total=(k+1)*nb; total>0; total--){
    int best=-1; i64 bestv=0;
    for(int e=0;e<=k;e++){ if(idx[e]>=nb) continue;
      i64 v=base[idx[e]]<<e;
      if(best<0 || v<bestv){ best=e; bestv=v; } }
    divs[nd++]=bestv; idx[best]++;
  }
  return nd;
}

// exact subset-sum: can Delta be formed from distinct divisors <= Delta?
static int exact_subset_sum(const i64 *divs,int nd,i64 Delta);

static int cmp_i64(const void *a,const void *b){
  i64 x=*(const i64*)a, y=*(const i64*)b; return (x>y)-(x<y);
}
// meet-in-the-middle generation with pruning sums<=Delta
static i64 *mitm_buf; static size_t mitm_len, mitm_cap; static int mitm_overflow;
static void mitm_gen(const i64 *d,int i,int end,i64 cur,i64 Delta){
  if(mitm_overflow) return;
  if(i==end){
    if(mitm_len>=mitm_cap){ mitm_overflow=1; return; }
    mitm_buf[mitm_len++]=cur; return;
  }
  mitm_gen(d,i+1,end,cur,Delta);
  if(cur+d[i]<=Delta) mitm_gen(d,i+1,end,cur+d[i],Delta);
}
static int exact_mitm(const i64 *d,int nd,i64 Delta){
  int half=nd/2;
  mitm_cap = (size_t)1<<25; // 33M sums cap
  mitm_buf = malloc(mitm_cap*sizeof(i64)); mitm_len=0; mitm_overflow=0;
  mitm_gen(d,0,half,0,Delta);
  if(mitm_overflow){ free(mitm_buf); return -1; }
  size_t na=mitm_len;
  qsort(mitm_buf,na,sizeof(i64),cmp_i64);
  // generate second half into a second buffer and look up
  i64 *bufA=mitm_buf;
  mitm_buf = malloc(mitm_cap*sizeof(i64)); mitm_len=0; mitm_overflow=0;
  mitm_gen(d,half,nd,0,Delta);
  if(mitm_overflow){ free(bufA); free(mitm_buf); return -1; }
  int found=0;
  for(size_t i=0;i<mitm_len && !found;i++){
    i64 need=Delta-mitm_buf[i];
    if(bsearch(&need,bufA,na,sizeof(i64),cmp_i64)) found=1;
  }
  free(bufA); free(mitm_buf);
  return found;
}
static int exact_bitset(const i64 *d,int nd,i64 Delta){
  size_t words=(size_t)(Delta/64)+1;
  u64 *bits=calloc(words,sizeof(u64)); bits[0]=1;
  for(int i=0;i<nd;i++){
    i64 v=d[i]; size_t wsh=(size_t)(v/64); int bsh=(int)(v%64);
    for(size_t w=words;w-- >0;){
      u64 val=0;
      if(w>=wsh){ val=bits[w-wsh]<<bsh;
        if(bsh && w>wsh) val|=bits[w-wsh-1]>>(64-bsh); }
      bits[w]|=val;
    }
  }
  int found=(bits[Delta/64]>>(Delta%64))&1ULL;
  free(bits); return found;
}
static int exact_subset_sum(const i64 *divs,int nd,i64 Delta){
  i64 d[8192]; int m=0;
  for(int i=0;i<nd;i++) if(divs[i]<=Delta) d[m++]=divs[i];
  // descending order prunes MITM better
  for(int i=0;i<m/2;i++){ i64 t=d[i]; d[i]=d[m-1-i]; d[m-1-i]=t; }
  if(Delta<=30000000LL) return exact_bitset(d,m,Delta);
  int r=exact_mitm(d,m,Delta);
  if(r<0){ fprintf(stderr,"MITM overflow Delta=%lld m=%d; falling back to bitset\n",Delta,m);
           return exact_bitset(d,m,Delta); }
  return r;
}

typedef struct { i64 n; int k,p,q,r,s,t; i64 Delta; } Term;
static Term *terms=NULL; static size_t nterms=0, terms_cap=0;
static void add_term(i64 n,int k,int p,int q,int r,int s,int t,i64 Delta){
  if(nterms>=terms_cap){ terms_cap=terms_cap?terms_cap*2:1024;
    terms=realloc(terms,terms_cap*sizeof(Term)); }
  terms[nterms++]=(Term){n,k,p,q,r,s,t,Delta};
}
static int cmp_term(const void *a,const void *b){
  i64 x=((const Term*)a)->n, y=((const Term*)b)->n; return (x>y)-(x<y);
}

int main(int argc,char **argv){
  if(argc<2){ fprintf(stderr,"usage: %s X [terms_outfile]\n",argv[0]); return 2; }
  i64 X=atoll(argv[1]);
  const char *outpath = argc>2?argv[2]:"terms.txt";
  // t < m/2 (def(m)>=4) and m*s<=X  =>  s < sqrt(X/2); sieve must cover it.
  int sieveN=30000000;
  if((i64)sieveN*sieveN*2<=X){ fprintf(stderr,"X too large for sieve\n"); return 2; }
  sieve(sieveN);
  double t0=(double)clock()/CLOCKS_PER_SEC;
  i64 cand=0, greedy_ok=0, rand_ok=0, exact_tested=0, exact_semi=0,
      weird_nonprim=0;
  int kmin=argc>3?atoi(argv[3]):1; int kmax=argc>4?atoi(argv[4]):62;
  int pmin=argc>5?atoi(argv[5]):0; int pmax=argc>6?atoi(argv[6]):2000000000;
  for(int k=kmin;k<=kmax;k++){
    i64 pow2=1LL<<k; if(k>=62) break;
    // smallest n for this k: 2^k*3*5*7*11
    __int128 minn=(__int128)pow2*3*5*7*11*13;
    if(minn>X) break;
    double A2=(double)((1LL<<(k+1))-1)/(double)pow2; // sigma(2^k)/2^k
    i64 cand_k0=cand;
    for(int ip=1;ip<nprimes;ip++){ int p=primes[ip]; if(p<pmin) continue; if(p>pmax) break; // p odd prime >=3
      if((__int128)pow2*p*p*p*p*p>X) break;          // n>2^k p^5
      double Ap=A2*(1.0+1.0/p);
      if(Ap*pow(1.0+1.0/(p+2),4)<=2.0*(1.0-1e-9)) break; // cannot be abundant
      for(int iq=ip+1;iq<nprimes;iq++){ int q=primes[iq];
        if((__int128)pow2*p*q*q*q*q>X) break;        // n>2^k p q^4
        double Apq=Ap*(1.0+1.0/q);
        if(Apq*pow(1.0+1.0/(q+2),3)<=2.0*(1.0-1e-9)) break;
        for(int ir=iq+1;ir<nprimes;ir++){ int r=primes[ir];
          if((__int128)pow2*p*q*r*r*r>X) break;      // n>2^k p q r^3
          double Apqr=Apq*(1.0+1.0/r);
          if(Apqr*pow(1.0+1.0/(r+2),2)<=2.0*(1.0-1e-9)) break;
          for(int is=ir+1;is<nprimes;is++){ int s_=primes[is];
          i64 m=pow2*(i64)p*q*r*s_;
          if(m>X/(s_+2)) break;                      // t>=s+2
          double Apqrs=Apqr*(1.0+1.0/s_);
          if(Apqrs*(1.0+1.0/(s_+2))<=2.0*(1.0-1e-9)) continue;
          i64 sigma_m=((1LL<<(k+1))-1)*(i64)(p+1)*(q+1)*(r+1)*(s_+1);
          i64 def=2*m-sigma_m;
          if(def<=0) continue;                       // m must be deficient
          i64 tmax=(sigma_m-1)/def;                  // Delta>0 exact bound
          i64 tmax2=X/m; if(tmax2<tmax) tmax=tmax2;
          if(tmax>=sieveN){ fprintf(stderr,"tmax %lld exceeds sieve\n",tmax); return 3; }
          int it0=prime_index_gt(s_);
          for(int it=it0;it<nprimes && primes[it]<=tmax;it++){
            int t=primes[it];
            i64 n=m*(i64)t;
            i64 Delta=sigma_m-(i64)t*def;            // >0 by tmax
            cand++;
            i64 divs[8192]; int nd=divisors_of(k,p,q,r,s_,t,divs);
            while(nd>0 && divs[nd-1]>Delta) nd--;   // larger divisors unusable
            i64 rem=Delta;
            for(int j=nd-1;j>=0;j--) if(divs[j]<=rem) rem-=divs[j];
            if(rem==0){ greedy_ok++; continue; }
            int ok=0;
            for(int trial=0;trial<400 && !ok;trial++){
              i64 rem2=Delta; u64 bits=0; int nbits=0;
              for(int j=nd-1;j>=0;j--){
                if(divs[j]>rem2) continue;
                if(nbits<3){ bits=rng_next(); nbits=64; }
                int take3=bits&7; bits>>=3; nbits-=3;
                if(take3==0) continue;
                rem2-=divs[j]; if(rem2==0){ ok=1; break; }
              }
            }
            if(ok){ rand_ok++; continue; }
            for(int trial=0;trial<20000 && !ok;trial++){
              i64 rem2=Delta; int sh=(trial%4==0)?4:(trial%4==1)?3:(trial%4==2)?2:1;
              u64 bits=0; int nbits=0;
              for(int j=nd-1;j>=0;j--){
                if(divs[j]>rem2) continue;
                if(nbits<sh){ bits=rng_next(); nbits=64; }
                int takev=bits&((1<<sh)-1); bits>>=sh; nbits-=sh;
                if(takev==0) continue;
                rem2-=divs[j]; if(rem2==0){ ok=1; break; }
              }
            }
            if(ok){ rand_ok++; continue; }
            exact_tested++;
            int semi=exact_subset_sum(divs,nd,Delta);
            if(semi){ exact_semi++; continue; }
            i64 sigma_n=sigma_m*(i64)(t+1);
            int prim=1;
            int pf[6]={2,p,q,r,s_,t};
            for(int i=0;i<6;i++){
              i64 d=n/pf[i]; i64 sd;
              if(i==0){
                sd=sigma_n/( (1LL<<(k+1))-1 ) * ((1LL<<k)-1);
              } else {
                sd=sigma_n/(pf[i]+1);
              }
              if(sd>=2*d) prim=0;
            }
            if(!prim){ weird_nonprim++; continue; }
            add_term(n,k,p,q,r,s_,t,Delta);
          }
          }
        }
      }
    }
    printf("k=%d cand_k=%lld cand=%lld terms=%zu elapsed=%.1fs\n",
           k,cand-cand_k0,cand,nterms,(double)clock()/CLOCKS_PER_SEC-t0);
    fflush(stdout);
  }
  qsort(terms,nterms,sizeof(Term),cmp_term);
  FILE *f=fopen(outpath,"w");
  fprintf(f,"# primitive weird n=2^k*p*q*r*s*t <= %lld : %zu terms\n",X,nterms);
  fprintf(f,"# n k p q r s t Delta\n");
  for(size_t i=0;i<nterms;i++)
    fprintf(f,"%lld %d %d %d %d %d %d %lld\n",terms[i].n,terms[i].k,terms[i].p,
            terms[i].q,terms[i].r,terms[i].s,terms[i].t,terms[i].Delta);
  fclose(f);
  printf("DONE X=%lld cand=%lld greedy_ok=%lld rand_ok=%lld exact_tested=%lld "
         "exact_semi=%lld weird_nonprim=%lld terms=%zu elapsed=%.1fs\n",
         X,cand,greedy_ok,rand_ok,exact_tested,exact_semi,weird_nonprim,
         nterms,(double)clock()/CLOCKS_PER_SEC-t0);
  return 0;
}
