# A 32-flip literal quintic unit needs at least 68 slots

The [parity and ternary phase screen](https://github.com/eliottcassidy2000/math/blob/0c5d80bc06b002140f09370b1b638e1a09381bf3/research/gilbreath-parity-minimum-units-ternary-aperture.md) first allowed 50 integer slots; the [quartic separating polynomial](https://github.com/eliottcassidy2000/math/blob/802cceb76f702650e17b4c700ec4315d4d2b6cde/research/gilbreath-quintic-50-slot-phase-extremum-excluded-by-quartic.md) excluded 50. Keeping the physical hole sets, rather than just their histograms, excludes an entire interval of 67 slots. This is a lower bound only; no 68-slot witness is claimed. The [published 32-flip construction](https://github.com/eliottcassidy2000/math/blob/fec32a19f25e5a1eeec43e0ae300893bb7826f7f/research/gilbreath-optimal-quintic-sextic-septic-unit-nonic-reserve.md) spans 247, using 248 slots.

## Reduction to two parity hole lists

Translate to [0,N−1], allowing either overall sign. For P=(z−1)^5Q with Q(1)=±1, Q(−1) is odd. At exactly 32 sites, attaining the extreme signed evaluation at −1 forces the selected signs to be (−1)^j up to overall sign. Vanishing of the zeroth moment forces sixteen selected sites of each parity.

Let d_i be the signed selected-site count in class i modulo 3; they sum to zero. For a primitive cube root ω, P(ω) has valuation exactly five at 1−ω since Q(ω) is a unit there. In the basis 1,ω the evaluation is (d_0−d_2)+(d_1−d_2)ω. The fourth power of (1−ω) generates the ideal (9); after dividing by 9, the fifth factor forces the two basis coefficients to sum to zero mod 3. Their sum is −d_2/3, so d_2 is divisible by 9, as are d_0 and d_1. A sixth factor would make the three normalized entries equal mod 3. Since their sum is zero and the sixth factor is absent, they are pairwise distinct mod 3. Also |d_i|≤16 from the parity totals. Thus d is a permutation of (9,−9,0).

Let Q and R now denote the even and odd **hole counts** in the three residue classes. If T is the signed ternary histogram of the whole interval, then Q−R=T−d. Enumerate the Q with the prescribed parity total, then R is fixed. For each feasible plan, write U for the signed vector of ordinary power sums of the whole interval in degrees 1 through 5. Let X and Y be the corresponding unsigned vectors for the even and odd holes. The exact final test is

```
X = Y + U + (0,0,0,0,±120).
```

This checks all four lower powers and the literal fifth payment, since 5!=120; the mass condition is already enforced. The hash only routes comparisons, not proofs: store every even hole mask in its bucket and redo the full integer comparison on every hit. All direct sums and masks are exactly represented by JS safe integers. The named physical seams, rather than merely the aggregate residue test, are what make the finite check conclusive; compare the [seam-label atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/named-seams-resolutions-and-neutral-guard-fibers.md).

Width 67 has 60 menus, 28,502,188 enumerated even hole sets and 18,420,666 odd hole sets across the menus. Exactly 191 routed comparisons survive the noninjective hash, and none passes the integer check. A negative result at width 67 excludes every smaller width by padding the translated support with unused endpoint slots.

## Replay

```js
const N=67;
const V=Array.from({length:2},(_,p)=>Array.from({length:3},(_,q)=>Array.from({length:N},(_,i)=>i).filter(i=>i%2===p&&i%3===q)));
const C=[Math.ceil(N/2)-16,Math.floor(N/2)-16], T=V[0].map((a,i)=>a.length-V[1][i].length);
const P=Array.from({length:N},(_,i)=>[i,i**2,i**3,i**4,i**5]), U=[0,0,0,0,0];
for(let i=0;i<N;i++)for(let k=0;k<5;k++)U[k]+=(-1)**i*P[i][k];
const K=[942886273,546345805,12889183,-134385601,147052945];
const H=s=>s.reduce((a,v,i)=>(a+Math.imul(K[i],v))|0,0),B=H(U),F=Math.imul(K[4],120),J=P.map(H),W=P.map((_,i)=>2**Math.floor(i/2));
const counts=[0,0];let menus=0,exact=0;
function list(p,Q,fn){
  const sums=[0,0,0,0,0];
  function walk(q,j,k,mask,h){
    if(q===3){counts[p]++;fn(mask,h,sums);return;}
    if(!k){walk(q+1,0,Q[q+1],mask,h);return;}
    const X=V[p][q];
    for(let i=j;i+k<=X.length;i++){
      const a=X[i];
      if(p)for(let i=0;i<5;i++)sums[i]+=P[a][i];
      walk(q,i+1,k-1,mask+W[a],(h+J[a])|0);
      if(p)for(let i=0;i<5;i++)sums[i]-=P[a][i];
    }
  }
  walk(0,0,Q[0],0,0);
}
for(const a of [-1,0,1])for(const b of [-1,0,1]){
  const d=[a,b,-a-b];if(d.some(x=>Math.abs(x)>1)||new Set(d).size!==3)continue;
  const delta=T.map((t,i)=>t-9*d[i]);
  for(let i=0;i<=C[0];i++)for(let j=0;j<=C[0]-i;j++){
    const Q=[i,j,C[0]-i-j],R=Q.map((v,k)=>v-delta[k]);
    if(Q.some((x,i)=>x>V[0][i].length)||R.some((x,i)=>x<0||x>V[1][i].length))continue;
    menus++;
    const seen=new Map();
    list(0,Q,(m,h)=>{const v=seen.get(h);if(v===undefined)seen.set(h,m);
       else if(typeof v==="number")seen.set(h,[v,m]); else v.push(m);});
    list(1,R,(_,h,s)=>{
      for(const e of [-1,1]){
        const value=seen.get((h+B+e*F)|0);if(value===undefined)continue;
        for(let m of (typeof value==="number"?[value]:value)){
          exact++;
          const z=[0,0,0,0,0];
          for(let j=0;m;j++,m=Math.floor(m/2))if(m%2)
            for(let k=0;k<5;k++)z[k]+=P[2*j][k];
          if(z.every((v,k)=>v===s[k]+U[k]+(k===4?e*120:0)))throw Error("unit found");
        }
      }
    });
  }
}
if([menus,...counts,exact].join()!=="60,28502188,18420666,191")throw Error("bad census");
console.log({menus,counts,exact});
```
