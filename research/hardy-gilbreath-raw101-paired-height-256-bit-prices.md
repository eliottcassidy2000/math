# Finer dyadic prices raise the raw101 modulus floor by two digits

Keep the exact fixed phase, tape, and 3,961 integer hole weights of [Heraclitus's paired-height dual](https://github.com/eliottcassidy2000/math/blob/c3d1e683ddcb01e0ca08ed609cfe40eef6df7919/research/heraclitus-gilbreath-raw101-paired-height-dual-1784.md). It prices log₂(p) with 32 subdivisions. Charging `b_p=floor(log₂(p^256))` instead reduces systematic undercharging across hundreds of primes. No weights are refitted, and the same disjoint-pair argument applies.

Use eight times the previous hole weights. Let c_p be the *unscaled* maximum class weight and W the unscaled total hole weight. For integer λ, define s_p=max(8c_p−λb_p,0). As in the previous certificate, each positive-surplus disjoint pair may subtract the minimum of the two surpluses, eight times each top-to-second weight gap, and eight times the overlapping weight of the top classes. Write S for the sum of surpluses and d for this exact matching discount. Then

    Σ_selected b_p ≥ ceil((8W−S+d)/λ).

The unconditional fixed-phase bounds are now:

| Extra-prime ceiling | λ | Surplus S | Pair discount d | Matched pairs | Lower bound on Σb_p | CRT modulus digits at least |
|---|---:|---:|---:|---:|---:|---:|
| unrestricted | 9230 | 17,966,064,176 | 5,185,644 | 208 | 1,486,001 | **1,786** |
| 4,217 | 8540 | 18,930,926,212 | 2,580,944 | 199 | 1,492,778 | **1,794** |
| 4,300 | 8930 | 18,385,944,678 | 2,656,808 | 201 | 1,488,620 | **1,789** |

The unrestricted and 4,217-ceiling digit bounds each improve by two. Beyond 17,301 a prime covers at most one hole, and eight times the largest hole weight is smaller than λb_p in the unrestricted row. Such primes have zero surplus, but their cost remains on the left. The comparison is integer-exact: M_0^256·2^(Σb_p) bounds M^256 below, with M_0 the fixed odd prime wheel through 101. No floating logarithm enters the proof. A positive surcharge on the guard count was not needed for these three certificates.

## Compact replay

Use `W,P,pack,E,wmax` from the pinned replay with the original `w` and original definition of E (its third entry is the unscaled candidate discount). Replace the final bound loop with:

```js
const base=P.reduce((u,p)=>u*BigInt(p),1n);
const b=p=>(BigInt(p)**256n).toString(2).length-1;
const Q=pack.map(d=>({...d,B:b(d.p)}));
for(const [C,l,S0,d0,n0,t0,k0] of [
 [17301,9230,17966064176,5185644,208,1486001,1786],
 [4217,8540,18930926212,2580944,199,1492778,1794],
 [4300,8930,18385944678,2656808,201,1488620,1789]
]){
 if(C===17301&&8*wmax>l*b(C))throw Error("unseen prime");
 const A=new Map(Q.map(x=>[x.p,x.p<=C?Math.max(0,8*x.a.v-l*x.B):0]));
 const S=[...A.values()].reduce((s,x)=>s+x,0);
 const E2=E.map(([u,v,w])=>[u.p,v.p,Math.min(8*w,A.get(u.p),A.get(v.p))])
   .filter(e=>e[2]>0).sort((a,b)=>b[2]-a[2]);
 let d=0,n=0;const used=new Set();
 for(const [p,q,w] of E2) if(!used.has(p)&&!used.has(q)){d+=w;n++;used.add(p);used.add(q);}
 const t=Math.ceil((8*W-S+d)/l);
 if(S!==S0||d!==d0||n!==n0||t!==t0)throw Error("integer replay");
 if((base**256n<<BigInt(t))<10n**BigInt(256*(k0-1)))throw Error("decimal bound");
}
```

As before, this prices a CRT certificate that makes skipped sites composite in one fixed phase. It does not prove the marked sites prime, give a bound on the least positive start, or change the guard-count bracket.
