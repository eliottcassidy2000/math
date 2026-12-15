# Sparse terminal pulses pay separately on both sides of their borrow cuts

Use the [terminal collar impulse formula](https://github.com/eliottcassidy2000/math/blob/553ccdf342bafe22a2dbc7088467ec8948597472/research/gilbreath-terminal-collar-anchor-rank-forces-mixed-parity.md). At a certified width P, fix a row e<P with full clipped rank P−e. Each marked terminal odd pulse j has impulse polynomial I_j(x)=binom(x,j)binom(x−j−1,n−j) modulo two, where n=s−e. Split a block coordinate x=Pq+u. Borrow in x−j−1 changes only between u=(j mod P) and u=(j mod P)+1, except when j mod P=P−1, in which case there is no interior boundary. For any interval J of clipped columns, an interior pulse contributes rank at most one if its borrow cut does not split J and at most two otherwise. The terminal correction ε has rank at most one. Thus *for every interval J contained in the P−e clipped columns*,
```
|J| ≤ m_e + ε + number of marked borrow cuts that split J.
```
This is because full clipped rank makes every subset of columns independent, and rank is subadditive across the pulse contributions. For comparison to a periodic word, the same inequality uses the discrepancy count in place of m_e and adds one to the right side, under the source's degree condition.

This refines the scalar 2m_e+ε≥P−e: the places of the borrow cuts constrain the interval capacity in addition to the raw pulse count. For example if all marked pulse residues lie outside the interior of a contiguous clipped interval of length w, the rank there is at most m_e+ε, so w cannot exceed m_e+ε. More generally every interval of length w there must intercept at least max(0,w−m_e−ε) borrow cuts, counted with multiplicity. This provides a deterministic geometry constraint on a later terminal collar, not a rank law for random primes or an exclusion of all mixed collars.

One can simultaneously trim excess rows from the newest-pivot certificate by taking the **lowest** nonzero pivot instead of the highest. At each sliding endpoint this stores an echelon basis with distinct earliest nonzero coordinates. Restriction to the first r rows retains precisely the pivots before r: later pivots vanish upon restriction, and earlier ones stay independent. Consequently, after one elimination, the largest oldest-row threshold over the sliding windows gives the exact minimum common prefix length R for the fixed width P. This is the same suffix-of-column span invariant as the usual newest-pivot replay, but with row ordering reversed to measure the first adequate anchored prefix rather than just verifying one supplied number of rows.

## Reproducible minimum-row replay

For P=32,1024,2048,4096 the exact row counts are respectively 37,1035,2060,4111. A certificate using (R+1)P anchored bits therefore gives depth thresholds 1216, 1060864, 4220928, 16842752 respectively. This only changes the point beyond which the same necessary width-specific constraints hold.

```js
function scan(P,R){
 const D=(R+1)*P, N=D+2, X=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+2));
 const mem=new Uint32Array((X>>>6)+1), b=new Uint8Array(D);
 for(let j=3;j*j<=X;j+=2)if(!(mem[j>>6]&(1<<((j>>1)&31)))){
  const z=j*j;for(let k=z;k<=X;k+=2*j)mem[k>>6]|=1<<((k>>1)&31);
 }
 let prev=3,k=0;for(let p=5;p<=X&&k<D;p+=2)if(!(mem[p>>6]&(1<<((p>>1)&31)))){b[k++]=((p-prev)>>1)&1;prev=p;}
 if(k!==D)throw Error("short sieve");
 const W=Math.ceil(R/32), A=new Int32Array(R*W), stamp=new Int32Array(R).fill(-1), u=new Int32Array(W);
 const years=[];const levels=[];let lo=P;
 for(let j=0;j<2*P-1;j++){
  u.fill(0);for(let i=0;i<R;i++)if(b[i*P+j])u[i>>5]|=1<<(i&31);
  let time=j,w=0;
  while(w<W){
   if(u[w]===0){w++;continue;}
   const pivot=(w<<5)+31-Math.clz32(u[w]&-u[w]), line=pivot*W;
   if(stamp[pivot]<0){
    A.set(u,line);stamp[pivot]=time;break;
   }
   if(stamp[pivot]<time){
    for(let l=w;l<W;l++){const t=A[line+l];A[line+l]=u[l];u[l]^=t;}
    const p=stamp[pivot];stamp[pivot]=time;time=p;
   }else{for(let l=w;l<W;l++)u[l]^=A[line+l];}
  }
  if(j>=P-1){let r=0,top=-1;for(let ii=0;ii<stamp.length;ii++)if(stamp[ii]>=j-P+1){r++;if(ii>top)top=ii};years.push(r);levels.push(top+1);lo=Math.min(lo,r);}
 }
 return {P,R,D,lo,prev,Max:Math.max(...levels),min:Math.min(...levels),phases:years.length,all:years.every(x=>x===P)};
}
for (const P of [32,1024,2048,4096]) console.log(scan(P,P+64));
```
