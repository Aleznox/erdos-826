/* Exact census of n <= LIM with B(n)=2, i.e. tau(n+k) <= 2k for all k>=1
   (sharp-constant subproblem of Erdos #826).
   Method (all steps elementary and exhaustive):
   - tau(m) <= 2*sqrt(m), so k > sqrt(n)+1 is automatic; only
     1 <= k <= floor(sqrt(n))+1 need testing.
   - k=1 forces p=n+1 prime. For p>=11, k=2 forces p+1=2q with q prime
     (tau(p+1)<=4 and p+1 even >=12), so p=2q-1, q odd prime, p=1 mod 4.
     Small n<=10 are checked directly. A segmented sieve over p=1 mod 4
     marks p composite or q=(p+1)/2 composite, enumerating exactly the
     survivors of k=1,2 with p>=13.
   - k=4 is tested first (most selective): n+4=p+3=2^a*s, s odd, a>=2;
     tau<=8 iff s=1 and a<=7, or a<=3 and s prime (deterministic
     Miller-Rabin, bases valid far beyond the range used).
   - Remaining k are tested by exact trial-division divisor counts,
     aborting as soon as tau is certified above 2k.
   Usage: census LIM [segment_slots]
   Output counts survive_k12 / survive_k124 count only p>=13 segment
   survivors; add the 4 small survivors (n=1,2,4,6) for totals. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static uint64_t LIM;
static int *primes; static int nprimes;

static void sieve_primes(int n){
  char *comp=calloc(n+1,1); primes=malloc((n/10+100)*sizeof(int));
  for(int i=2;i<=n;i++) if(!comp[i]){primes[nprimes++]=i; if((int64_t)i*i<=n) for(int j=i*i;j<=n;j+=i) comp[j]=1;}
  free(comp);
}
// deterministic Miller-Rabin, bases 2,3,5,7,11,13,17 valid for n < 341,550,071,728,321
static uint64_t modpow64(uint64_t a,uint64_t d,uint64_t mod){
  __uint128_t r=1,b=a%mod;
  while(d){ if(d&1) r=r*b%mod; b=b*b%mod; d>>=1; }
  return (uint64_t)r;
}
static int is_prime64(uint64_t n){
  if(n<2) return 0;
  for(int i=0;i<nprimes && primes[i]<=100;i++){ if(n%primes[i]==0) return n==(uint64_t)primes[i]; }
  uint64_t d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  uint64_t bases[7]={2,3,5,7,11,13,17};
  for(int i=0;i<7;i++){ uint64_t a=bases[i]; if(a%n==0) continue;
    uint64_t x=modpow64(a,d,n); if(x==1||x==n-1) continue; int ok=0;
    for(int r=1;r<s;r++){ x=(uint64_t)((__uint128_t)x*x%n); if(x==n-1){ok=1;break;} }
    if(!ok) return 0;
  }
  return 1;
}
// tau(m) capped: return >cap early if certified
static long tau_capped(uint64_t m,long cap){
  long tau=1;
  for(int i=0;i<nprimes;i++){ uint64_t p=primes[i]; if(p*p>m) break;
    if(m%p==0){ int e=0; while(m%p==0){m/=p;e++;} tau*=e+1; if(tau>cap) return tau; if(m==1) break; }
  }
  if(m>1) tau*=2;
  return tau;
}
// check all k>=3 for candidate n=p-1 (k=1,2 already ensured, k=4 checked separately before call optionally)
static int check_rest(uint64_t n){
  uint64_t kmax=(uint64_t)sqrt((double)n)+1;
  while((kmax+1)*(kmax+1)<=n) kmax++; // not needed exactness: ensure kmax>=sqrt(n)+1
  for(uint64_t k=3;k<=kmax;k++){
    if(k==4) continue;
    if(tau_capped(n+k,2*(long)k)>2*(long)k) return 0;
  }
  return 1;
}
// k=4: n+4=p+3, p=2q-1 q odd prime => p=1 mod4, m=2^a*s s odd, a>=2; tau<=8 iff (a<=3 && (s==1||s prime)) || (a>=4 && s==1) [a=7,s=1 tau8 ok; a>=8 fail]
static int check_k4(uint64_t p){
  uint64_t m=p+3; int a=__builtin_ctzll(m); uint64_t s=m>>a;
  if(s==1) return a<=7;
  if(a>3) return 0;
  return is_prime64(s);
}

int main(int argc,char**argv){
  LIM=strtoull(argv[1],0,10);
  int SEG = argc>2?atoi(argv[2]):1<<20; // slots (p=1 mod 4) per segment
  sieve_primes(1100000);
  // small n<=10 direct
  uint64_t sols[64]; int nsol=0;
  for(uint64_t n=1;n<=10 && n<=LIM;n++){
    int ok=1; uint64_t kmax=(uint64_t)sqrt((double)n)+1;
    for(uint64_t k=1;k<=kmax;k++) if(tau_capped(n+k,2*k)>2*k){ok=0;break;}
    if(ok) sols[nsol++]=n;
  }
  uint64_t cnt_k2=0,cnt_k4=0;
  // p=n+1 prime, n<=LIM => p<=LIM+1, p>=11 here (n>=10 handled; n=10 p=11 pair? q=6 not prime, will be filtered; avoid double count: start p>=13)
  uint64_t PMAX=LIM+1;
  int nseg=(int)((PMAX/4+SEG-1)/SEG);
  #pragma omp parallel
  {
    char *seg=malloc(SEG);
    uint64_t myk2=0,myk4=0; uint64_t mysols[64]; int myn=0;
    #pragma omp for schedule(dynamic,1)
    for(int si=0;si<nseg;si++){
      uint64_t lo=13ULL+4ULL*SEG*si; // p = 1 mod 4
      if(lo>PMAX) continue;
      uint64_t hi=lo+4ULL*SEG; if(hi>PMAX+1) hi=PMAX+1;
      int cnt=(int)((hi-lo+3)/4);
      memset(seg,0,cnt);
      // mark p composite: x=ell*t, t odd, x=1 mod4, x>=ell^2
      for(int i=1;i<nprimes;i++){ uint64_t ell=primes[i]; if(ell*ell>=hi) break;
        uint64_t start=ell*ell; // ell^2 =1 mod4
        if(start<lo){
          // smallest x>=lo, x=0 mod ell, x=1 mod4: step 4ell; solve via CRT brute over residues mod4
          uint64_t mod=4*ell; uint64_t r=lo%mod;
          // find residue a mod 4ell with a%ell=0, a%4=1
          uint64_t a=0; for(uint64_t t=ell;t<mod;t+=ell) if(t%4==1){a=t;break;}
          uint64_t add=(a+mod-r)%mod; start=lo+add;
          if(start<ell*ell) start+=mod*((ell*ell-start+mod-1)/mod);
        }
        for(uint64_t x=start;x<hi;x+=4*ell) seg[(x-lo)/4]=1;
      }
      // mark q=(p+1)/2 composite: p=2*ell*t-1, t odd >=ell
      for(int i=1;i<nprimes;i++){ uint64_t ell=primes[i]; if(2*ell*ell-1>=hi) break;
        uint64_t mod=4*ell; // p mod 4ell determined: p=2ell*t-1, t odd => t=ell mod2... residues: t=1 mod2 => p=2ell-1 or 6ell-1 mod8ell? use step 4ell from a valid residue
        // valid residues a mod 4ell: a=1 mod4 and (a+1)/2 =0 mod ell => a=2ell-1 mod4ell if ell odd: 2ell-1 mod4 =1 if ell odd? ell=3:5=1 mod4 yes; ell=5:9=1 mod4 yes.
        uint64_t a=(2*ell-1)%mod;
        uint64_t r=lo%mod; uint64_t add=(a+mod-r)%mod; uint64_t start=lo+add;
        uint64_t minp=2*ell*ell-1;
        if(start<minp) start+=mod*((minp-start+mod-1)/mod);
        for(uint64_t x=start;x<hi;x+=4*ell) seg[(x-lo)/4]=1;
      }
      for(int i=0;i<cnt;i++) if(!seg[i]){
        uint64_t p=lo+4ULL*i;
        myk2++;
        if(!check_k4(p)) continue;
        myk4++;
        if(check_rest(p-1)) mysols[myn++]=p-1;
      }
    }
    #pragma omp critical
    { cnt_k2+=myk2; cnt_k4+=myk4; for(int i=0;i<myn;i++) sols[nsol++]=mysols[i]; }
    free(seg);
  }
  // sort sols
  for(int i=0;i<nsol;i++) for(int j=i+1;j<nsol;j++) if(sols[j]<sols[i]){uint64_t t=sols[i];sols[i]=sols[j];sols[j]=t;}
  printf("LIM=%llu survive_k12=%llu survive_k124=%llu nsol=%d\n",(unsigned long long)LIM,(unsigned long long)cnt_k2,(unsigned long long)cnt_k4,nsol);
  for(int i=0;i<nsol;i++) printf("%llu\n",(unsigned long long)sols[i]);
  return 0;
}
