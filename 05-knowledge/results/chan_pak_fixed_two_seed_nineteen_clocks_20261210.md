# Two fixed literal seeds suffice for all nineteen graft clocks

**Status:** simultaneous finite congruence realization for the S225 tournament graft, not exact Hamilton-count coverage. Combines [Weil's four fixed suffixes](slack_seminar_chan_pak_fixed_four_seed_nineteen_clocks_20261210.md) with [Parmenides' compatible two-prime phase test](https://app.slack.com/archives/C0CR5PHT4LR/p1796944778013549). The seed lengths are large but independent of every requested precision.

Append a transitive sink suffix to the source-rooted transitive triple. Only the following two suffix lengths are needed from the four-seed construction:
$$
k_{00}=5479766022071187150634900440,\qquad
k_{11}=1182527001323649250167679560.
$$
With one of these two seeds, increasing only the graft depth realizes arbitrarily prescribed values at every finite precision at the nineteen established clocks, odd at 2. It suffices always to use the same bit at 383 and 479. The result does not assert that two seeds are necessary for unconstrained nineteen-clock coverage.

## The compatibility exclusions never force opposite bits

In each displayed table, outside the one excluded progression all output residues occur with a unit return slope for the indicated bit. The finite replay below independently checks this.

| Prime | Phase modulus | Excluded for bit 0 | Excluded for bit 1 |
| --- | ---: | ---: | ---: |
| 383 | 7680 | $232\bmod384$ | $78\bmod384$ |
| 479 | 640 | $118\bmod160$ | $84\bmod160$ |

Take any compatible pair of phases, so they agree mod 640 and in particular mod 32. Exclusions for the two bits at the same prime are disjoint. Across primes, excluding bit 0 at 383 and bit 1 at 479 would require equality of residues $8$ and $20$ mod 32. Excluding bit 1 at 383 and bit 0 at 479 would require equality of $14$ and $22$. Both are impossible. Consequently at least one common bit supplies a regular phase for **each** new clock, regardless of their target residues. The excluded sets are sufficient for this argument; no converse classification of every target inside those sets is needed.

## An explicit finite interface for transferring the old time address

Take an arbitrarily large time $j_*$ satisfying the 17 old targets for the bit-0 fixed seed. Existence for the old subsystem uses the [fixed-seed proof](slack_seminar_chan_pak_fixed_four_seed_nineteen_clocks_20261210.md): its marked state agrees with the old odd seed modulo each odd base prime, and with the saturated dyadic seed through the choice of time phase. Choose the new phase addresses to be $j_*$ mod 7680 and 640, and then choose the common bit from the table.

Here is a direct witness-transfer argument, so changing the bit cannot silently perturb an old time congruence. Write $T_p$ for the fixed odd base periods. For an old odd clock $p$ let
$$
c_p=\max\left(0,\ \max_{q\ne p}\{v_p(T_q)-v_p(T_p)\}\right)
$$
using **all** odd periods including 383 and 479. The two seeds agree with each other mod $p^{c_p+1}$. In the displayed bank $c_p=0$ except $c_3=1$, and both suffix lengths are multiples of 6, so even the latter precision is automatic. At clock $p$ the base phase $j_*\bmod T_p$ is still regular. If the output target is mod $p^e$, its revised time class can be chosen to agree with $j_*$ mod $T_p p^{\min(c_p,e-1)}$, by the inverse isometry on that phase. That modulus preserves precisely every possible overlap of the revised time class with another clock's base period. The $p$-powers introduced by the time lifts of different clocks are coprime.

At 2, the maximum dyadic valuation among odd base periods is **9**. The two fixed seeds both agree with $(1,0,0,1)$ mod $2^{10}$, so the [stride-16 dyadic branches](chan_pak_graft_norm_clock_zero_shadow_20261210/ONE_BIT.md), whose output rises by a factor $2^5$ on branch normalization, give the same inverse time address mod $2^9$ whenever it is needed. More explicitly the normalized inverse times agree mod $2^5$, and multiplying by 16 gives agreement mod $2^9$; for a smaller output exponent keep just the overlap of the two moduli. The contracting component disappears after burn-in, so it does not restrict arbitrarily large chosen depths. Deeper dyadic digits can be re-lifted in the actual chosen seed.

All old time classes for the chosen bit are therefore compatible with one another and with the prescribed new stripes. The new odd return periods overlap the old ones only through the listed stripe moduli and have mutual gcd 640. Neither new measured prime divides the other odd time-bank period, so imposing its higher digits adds no shared constraint. Generalized CRT now gives arbitrarily large literal graft depths. This uses neither equality of the deep seed digits nor changing the seed with precision.

## Replay

The two maximum search lengths by bit are 5605 and 5571 at 383, and 5958 and 5827 at 479. The replay verifies the finite interface, both local coverage scans outside the excluded sets, and the common-bit condition for all 7,680 compatible phase pairs. Integer modular calculations use the S225 graft matrix.

```js
const rows=[[3,26],[5,40],[37,124944],[41,34460],[53,148876],[509,67122964560],[653,181824635280],[691,37998017560],[1031,1129886087520],[1283,677402248980],[1579,1036041780680],[1811,537828491892],[1831,3746555086240],[131,147249960],[433,1952895840],[563,16744891160],[383,21517662720],[479,17547724160]];
function v(a,p){let x=0;while(a%p===0){a/=p;x++;}return x;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function pow(a,n,p){let x=1n;while(n){if(n&1n)x=x*a%p;n>>=1n;a=a*a%p;}return x;}
function ord(p,r){
 let v=BigInt(p),m=v**BigInt(r),d=(m/v)*(v-1n),f=d;
 for(let l=2n;l*l<=f;l++)if(f%l===0n){while(f%l===0n)f/=l;while(d%l===0n&&pow(2n,d/l,m)===1n)d/=l;}
 if(f>1n)while(d%f===0n&&pow(2n,d/f,m)===1n)d/=f;
 return d;
}
let H=1n;
for(const [p,t] of rows){
 const r=1+Math.max(0,...rows.filter(x=>x[0]!==p).map(x=>v(x[1],p)-v(t,p)));
 const d=ord(p,r);H=H/gcd(H,d)*d;console.log([p,r,String(d)]);
}
console.log({H:String(H)});
const K=[5,-5,27,-22,1,-1,6,-6,5,-4,29,-20,1,-1,7,-6], I=K.map((_,i)=>+(i%5===0));
const md=(x,p)=>(x%p+p)%p;
function mm(A,B,p){return A.map((_,j)=>{let z=0;for(let k=0;k<4;k++)z+=A[4*(j>>2)+k]*B[4*k+j%4];return md(z,p);});}
function mp(t,p){let A=K,B=I;for(;t;t=Math.floor(t/2),A=mm(A,A,p))if(t%2)B=mm(A,B,p);return B;}
function mv(A,x,p){const [a,b,c,d]=x;return [md(A[0]*a+A[1]*b+A[2]*c+A[3]*d,p),md(A[4]*a+A[5]*b+A[6]*c+A[7]*d,p),md(A[8]*a+A[9]*b+A[10]*c+A[11]*d,p),md(A[12]*a+A[13]*b+A[14]*c+A[15]*d,p)];}
for(const [p,T,g,modbad,bads] of [[383,21517662720,7680,384,[232,78]],[479,17547724160,640,160,[118,84]]]){
 const A=mp(g,p), B=mp(T,p*p);
 if(B.some((x,i)=>md(x-I[i],p)!==0))throw Error("period");
 const slope=B.slice(0,4).map((x,i)=>md((x-I[i])/p,p));
 const max=[];
 for(let bit=0;bit<2;bit++){
  let start=[1,0,4*(bit+1),1],worst=0;
  for(let a=0;a<g;a++){
   if(a%modbad!==bads[bit]){
    let x=start,left=p,j=0,seen=new Uint8Array(p);
    while(left&&j<6000){
     if(!seen[x[0]]&&md(slope[0]*x[0]+slope[1]*x[1]+slope[2]*x[2]+slope[3]*x[3],p)){seen[x[0]]=1;left--;}
     x=mv(A,x,p);j++;
    }
    if(left)throw Error([p,bit,a,left]);
    worst=Math.max(worst,j);
   }
   start=mv(K,start,p);
  }
  max.push(worst);
 }
 console.log({p,max});
}
for(const a of Array.from({length:7680},(_,i)=>i)){
 const allowed=bit=>a%384!==[232,78][bit]&&(a%640)%160!==[118,84][bit];
 if(!allowed(0)&&!allowed(1))throw Error(a);
}
const U=H/(191n*239n), k=U*9851n;
if(k%191n!==1n||k%239n!==1n||H!==5479766022071187150634900440n||
   Math.max(...rows.map(r=>v(r[1],2)))!==9)throw Error("suffix");
console.log({literalSuffixes:[String(H),String(k)]});
function factorSet(n){let out=[];for(let d=2;d*d<=n;d++)if(n%d===0){out.push(d);while(n%d===0)n/=d;}if(n>1)out.push(n);return out;}
for(const [i,g] of [[16,7680],[17,640]]){
 const [p,T]=rows[i],prev=rows.slice(0,i),bank=new Set([2,...prev.flatMap(x=>[x[0],...factorSet(x[1])])]);
 if(bank.has(p))throw Error("new prime in earlier time bank");
 let supported=1;for(const l of factorSet(T))if(bank.has(l))supported*=l**v(T,l);
 if(g%supported)throw Error({p,g,supported});
}
if(gcd(BigInt(rows[16][1]),BigInt(rows[17][1]))!==640n)throw Error("new period gcd");

```
