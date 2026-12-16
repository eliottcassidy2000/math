# The fixed Collatz pair has no third fresh square join through 64 steps

This extends [the 63-step certificate](https://github.com/eliottcassidy2000/math/blob/fd458d4fd23e6e8bdf5f571fe68ee4f1876d7d7f/research/heraclitus_collatz_third_square_join_exclusion_63_full_ternary_phase.md) for the original two sharp length-32 tapes. For every rung k≥7 and every allowed shared Pell seed, no third smaller source with a square raw sum can use a fresh reverse tape of length at most 64 during the initial repeated 110 ascent. This does not test other pairs or later landings.

Use the [exact ternary prefix guard](https://github.com/eliottcassidy2000/math/blob/502ecadf9898e70d49e309b0a44ec72b943f0967/research/collatz-third-square-join-marked-prefix-congruence.md) with the seven-address table (before imposing the P−1 and 2^17 banks). It leaves 11,465,519 terminal height/ternary candidates and 574,346 pass the dyadic square test. Keeping the original prime tests from the [61-step replay](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md) leaves 11 tapes after the five-digit guard.

All 11 land at forward step 4. Their full marked phases rule all of them out. In enumeration order the pairs (length, odd inverse count) and a veto prime are:
```
64, 41: 1459
64, 43: 1459
63, 41: 8191
64, 41: 6803
64, 41: 3583
62, 40: 1459
64, 41: 3457
63, 42: 3889
64, 41: 4801
64, 41: 1459
64, 41: 1459
```

## Reproduce the 11 tapes

In the 61-step replay replace its `enumerate` function with the following, set L=64, and replace its final assertions by `assert(result.counts.join()==="11465519,574346"); assert(open.length===11); console.log(open)`. All remaining functions are unchanged. The replacement uses the same height cutoff and dyadic rule.
```js
const enumerate=(L)=>{
const pow=(b,e)=>b**BigInt(e), p2=e=>p2s[e],p3=e=>p3s[e];
const R=2944409909n; const counts=[0,0],surv=[]; const p2s=Array.from({length:1200},(_,i)=>2n**BigInt(i)),p3s=Array.from({length:1200},(_,i)=>3n**BigInt(i));
const loc=(n,N,D)=>{if(!n)return true;let v=0;while(!(n%2n)){v++;n/=2n;} return v%2===0&&n*D%p2(Math.min(3,N-v))===1n;};
for(let q=1;pow(9n,q)*p2(L)<2n*pow(8n,q)*p3(L);q++)for(const r of [1,2]){
const j=3*q+r,k0=Math.max(7,q+1),B0=p2(3*k0),A=p3(2*q+r),dj=p2(j),d=r===1?7n:10n;
const g=2*q+r, top=Math.min(L,g+23), dt=p3(top), id=inv(dj,dt), P=14755320499n,J=p3(20),K=92064214136n; const b27=[1n,4n,9n,10n,13n,19n,22n].map(x=>mod((8n*J*x+K)*inv(P,dt),dt)); const tab=Array.from({length:L+1},()=>[]);
function dfs(l,h,c,w){
const a=A*p2(l),dh=p3(h),D=dj*dh,b=dj*c;
let T=tab[l][h]; if(!T){ const m=p3(Math.min(h,g+23)); const allowed=[...new Set(b27.map(B=>mod(-a*B*id,m)))];tab[l][h]=T=[m,allowed]; } const residue=mod(c,T[0]);if(!T[1].includes(residue))return;
if(a<D || a*B0+b<(B0-5n)*D){
counts[0]++;
const co=c-d*dh,ca=a+A*dh;let v=0, t0=co;
while(t0%2n===0n){v++;t0/=2n;}
for(let k=k0;k<=Math.max(k0,Math.floor((v+j+5)/3));k++){
const t=3*k-j,N=t+3,m=p2(N),z=((ca*p2(t)+co)%m+m)%m;
if(loc(z,N,dh)){counts[1]++;surv.push([j,l,h,c.toString(),w,k0,ca.toString(),co.toString()]);break;}
}}
if(l===L)return;
const n=L-l, aa=a*p2(n),bb=(b+D)*p2(n)-D*p3(n),dd=D*p3(n);
if(aa>=dd && aa*B0+bb>=(B0-5n)*dd)return;
dfs(l+1,h,2n*c,w+'0');dfs(l+1,h+1,2n*c-dh,w+'1');
}
dfs(1,0,-2n*d,'0');
}
return {counts,surv};};
```

## Full phase check

The following uses the functions through `classes` from the 63-step replay. For each tape, the attached prime is prime by trial division. The clock orbit can be scanned over p−1 or p+1 as appropriate, and the exact phase test uses pairwise gcd compatibility including all six pairs of residues. A failure means **no** compatible square residue at that prime.

```js
const witnessed = [[[4,64,41,"-356142813377825499039","0011100011111110000110110110110110001111111110011011111001101011",7,"1482832992173769126513","-611453788018021003860"],1459],[[4,64,43,"-996751383691078559511","0011100011111110000110110110110110101111111101101011011111101011",7,"9361000209642658989561","-3294550155452838102900"],1459],[[4,63,41,"-748240331314001081904","001110001111111000011011011011011010111111110111010111111110000",7,"1233801947178690179697","-1003551305954196586725"],8191],[[4,64,41,"-662785741507330513944","0011100011111110000110110110110110101111111110011011011011111000",7,"1482832992173769126513","-918096716147526018765"],6803],[[4,64,41,"-1001651867156440665243","0011100011111110000110110110110110101111111111101011110100000111",7,"1482832992173769126513","-1256962841796636170064"],3583],[[4,62,40,"-100070154515562772149","00111010111111100010110100100001011111110101111111100111101011",7,"452772489892076551035","-185173812728961273756"],1459],[[4,64,41,"-354898532774159638047","0011101011111110001011010010000101111111011011110010111111101011",7,"1482832992173769126513","-610209507414355142868"],3457],[[4,63,42,"-491166825213865029597","001110101111111000101101101101100010011111111011111101101101011",7,"3203343751545912645459","-1257099749134451544060"],3889],[[4,64,41,"-1046059563765363790248","0011101011111110001011011011011000100111111111101101111101101000",7,"1482832992173769126513","-1301370538405559295069"],4801],[[4,64,41,"-422892020237096523807","0011101011111110001011011011011000110111011010110111010111101011",7,"1482832992173769126513","-678202994877292028628"],1459],[[4,64,41,"-532569829772846826783","0011101011111110001011011011011000110111011110111110001011101011",7,"1482832992173769126513","-787880804413042331604"],1459]];
const same=(a,m,b,n)=>(a-b)%gcd(m,n)===0n;
for(const [t,p] of witnessed) {
  for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("prime");
  const [F,A,B,phase]=classes(t);
  const q=BigInt(p),sq=new Uint8Array(p);
  for(let n=0;n<p;n++)sq[n*n%p]=1;
  const period=sq[6%p]?p-1:p+1,D=BigInt(period);
  const a=Number(mod(A*F,q)), b=Number(mod(B*F,q));
  let x=1,y=1;
  for(let e=0;e<period;e++){
    const z=BigInt(e);
    if(sq[(a*y*y+b)%p]&&phase.some(([s,m])=>same(z,D,s,m)&&
      E.some(r=>same(z,D,r,P-1n)&&same(s,m,r,P-1n)&&
      ES.some(t=>same(z,D,t,131072n)&&same(s,m,t,131072n)&&same(r,P-1n,t,131072n)))))throw Error("not vetoed");
    [x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];
  }
  if(x!==1||y!==1)throw Error("period");
}
```
