# Exact erasure and lie distances for aligned Lucas block reads

This sharpens the [aligned pending-bit rank theorem](https://github.com/eliottcassidy2000/math/blob/cd20ba0ba1c8126e573d8218f63f5f401d1d7648/research/gilbreath-inverse-pascal-aligned-window-cut-rank.md). Taking an invertible XOR of physical rows preserves dimension but need not preserve Hamming distance. The correct extremum comes from representing each low monomial by its own code across the high blocks. The theorem concerns the pending XOR word *before* a wheel filter; filtering can remove ambiguous pairs and improve a budget. It does not decode wheel visited-residue records or the actual prime gap tape.

## Physical read, not transformed coordinates

There are H named aligned blocks, with high addresses a in A, and B=2^b low addresses t per block. The past free marks at low label s have high labels J_s. Let V_s⊂F₂^A be the column span of vectors ([h is a submask of a]) indexed by h in J_s. Lucas gives the output at a,t as the a-coordinate of

    F(t) = ∑_s v_s · ∏_(j in s) t_j,   with independent v_s ∈ V_s.

The individual v_s are the pending coefficients, not the possibly many original raw-bit representatives of one coefficient. The map from the coefficient tuple to all physical outputs is injective, by Boolean monomial expansion on each complete low cube. Any fixed past data give a common affine offset and can be subtracted without changing distances.

Erase a set E of entire named high blocks. Define δ_s(E) as the least Hamming weight of the restriction to A minus E of a **nonzero original** v_s in V_s. Put δ_s=∞ for a zero carrier; allow δ_s(E)=0 when it loses a direction. Exactly the following number of pending dimensions are erased:

    ∑_s dim{v ∈ V_s : support(v)⊂E}.

The minimum physical-cell distance between distinct coefficient tuples on the survivors is **exactly**

    D(E) = min_s 2^(b−|s|) δ_s(E).

Here |s| is bit count. An all-lost word yields D(E)=0 and means the original tuple cannot be reconstructed even without additional noise.

## Proof and the mixed threshold

For a nonzero difference word choose a monomial s of maximum degree among its nonzero coefficients. At every surviving block where v_s is nonzero, the scalar Boolean polynomial has degree |s| and is nonzero. It is 1 on at least 2^(b−|s|) cells. This is the standard [Reed–Muller distance bound](https://people.csail.mit.edu/dmoshkov/courses/codes/lec5-venkat.pdf), or follows by splitting f=g+x_b h: if h is nonzero, wt(g)+wt(g+h)≥wt(h); otherwise the weight doubles on the smaller cube. The same s works for all these blocks. Equality follows by keeping only a minimizing monomial coefficient and a minimizing v_s. This is why no nesting of the high carriers is needed.

For an adversarial choice of e erased blocks, the worst-case distance is

    min_s 2^(b−|s|) max(0,d_s−e),     d_s = δ_s(∅).

A worst placement erases as many blocks as possible from one minimum-weight coefficient of the chosen monomial. In particular, the pure erasure condition is e<min_s d_s. With q additional flagged *individual cell* erasures and t flipped physical cells, the exact worst-case criterion is **2t+q < D** for the appropriate fixed or worst-position D. This is a unique-decodability bound, not a claim of an efficient decoder. The symbol weights here are physical Hamming weights before any row reduction.

The same proof applies if every surviving block exposes only the same coordinate face of the low cube: discard monomials using a fixed-zero bit, remove fixed-one bits from each remaining label, and sum the corresponding V_s in a common merged label. For reconstructing the **original** tuple, any noninjectivity of this merge is additional loss; the distance formula then describes the merged tuple. Different or irregular low-cell subsets per block need a different test.

## The bottleneck can change after one missing block

Take b=2 and six high addresses 8,9,10,11,12,13. Use past indices 8 and 3, so the constant low monomial has the high mask for h=2 (only blocks 10,11) and the full-degree one has the high mask for h=0 (all six). With no block erasures the full-degree monomial sets distance 6, while the constant has distance 8. After one adversarial erased block, the distances are respectively 5 and 4. The constant monomial now sets the threshold. With two erased blocks the constant coefficient can be lost entirely, although every surviving high cell may be noiseless. This is a literal Lucas fixture, not just a freely chosen vector-valued polynomial.

## Replay

```js
const ck=x=>{if(!x)throw Error("distance mismatch")};
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
const wt=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};
const inc=(a,b)=>(a&b)===a;
function span(g){const s=[0];for(const v of g){if(s.includes(v))continue;s.push(...s.map(x=>x^v));}return s;}
function check(b,A,J){
 const B=1<<b;
 const V=Array.from({length:B},(_,s)=>span(J.filter(j=>j%B===s).map(j=>A.reduce((v,a,i)=>v|(+inc(j>>b,a)<<i),0))));
 let words=[0n];
 for(let s=0;s<B;s++){
   const x=V[s].map(v=>{let w=0n;for(let i=0;i<A.length;i++)if(v>>i&1)for(let t=0;t<B;t++)if(inc(s,t))w|=1n<<BigInt(i*B+t);return w;});
   words=words.flatMap(v=>x.map(y=>v^y));
 }
 if(words.length===1)return 0;
 ck(new Set(words).size===words.length);
 const win=Array(A.length+1).fill(Infinity);
 for(let e=0;e<1<<A.length;e++){
   const keep=A.reduce((m,_,i)=>m|((e>>i&1)?0n:((1n<<BigInt(B))-1n)<<BigInt(i*B)),0n);
   const p=Math.min(...V.map((vv,s)=>vv.length<2?Infinity:(B>>pc(s))*Math.min(...vv.slice(1).map(v=>pc(v&~e)))));
   const actual=Math.min(...words.slice(1).map(w=>wt(w&keep)));
   ck(p===actual);win[pc(e)]=Math.min(win[pc(e)],actual);
 }
 const ds=V.map(v=>v.length<2?Infinity:Math.min(...v.slice(1).map(pc)));
 for(let e=0;e<=A.length;e++)ck(win[e]===Math.min(...ds.map((d,s)=>(B>>pc(s))*Math.max(0,d-e))));
 return 1<<A.length;
}
let seed=44571;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>17)%n;};
let checks=0;
for(let r=0;r<192;r++){
 const b=r%4,B=1<<b;
 const A=Array.from({length:8},(_,i)=>8+i).filter(()=>rand(3)!==0).slice(0,6);
 if(!A.length)continue;
 const J=[...new Set(Array.from({length:1+rand(10)},()=>1+rand(8*B-1)))];
 checks+=check(b,A,J);
}
checks+=check(2,[8,9,10,11,12,13],[8,3]);
console.log({checks});
```

## Different downward-closed low read sets in each high block

Allow each surviving high block a to read its own downward-closed low set T_a. Put w_(a,s)=#{t∈T_a:s⊆t}. The physical distance for fixed erased blocks E is exactly

    min_s min_(0≠v∈V_s) ∑_(a∉E,v(a)=1) w_(a,s).

For e adversarial block erasures, subtract the e heaviest positive terms for each v before minimizing. Lost dimensions are obtained by shortening each V_s to the coordinates with w_(a,s)=0 or a∈E and summing the ranks; the restricted zeta transform on each downset is still unit triangular. Example: a tied constant coefficient on a four-cell block and a two-cell downset has distance 6. Losing one full block takes it to 2 in the worst case, not 3.

## A decoder using unequal numbers of complete faces

Apply the [disjoint-face decoder for full blocks](https://github.com/eliottcassidy2000/math/blob/34115251af37816d8d0908ec663d4d4e87b1c7a0/research/gilbreath-lucas-disjoint-face-decoder-sharp-fault-budget.md) in decreasing lex order of monomials. After subtracting already-decoded larger terms, for each t∈T_a containing s, read the parity on the face with free coordinates s and all other bits fixed to t outside s. This whole face is present by downward closure. Its parity is v_s(a): a remaining term cannot strictly contain s, and any term omitting a coordinate of s cancels. For fixed s the faces are disjoint, even though different high blocks supply different numbers of faces. They provide w_(a,s) repeated readings of v_s(a). The distance of this weighted repetition of V_s is the formula inside the minimum above, so any 2t+u below the global budget uniquely decodes each coefficient in sequence. A wrong face costs at least one wrong physical cell, and an erased face at least one flagged cell. Subtraction does not change the physical error mask. One monomial attains the distance bound via its upper support, so it is sharp. This gives exact decoding without combining the candidate spaces of multiple low coefficients, though individual high-code decoding need not be efficient.

The same bounds can be seen as a footprint: for scalar f with leading monomial s on a downset, the functions x^(t minus s) f for t containing s have distinct leading monomials and are supported on the support of f. Adjoining the same complement, disjoint from s, cannot restore the first lex bit a lower term lost to s. Hence the weight is at least the number of such t.

Independent replay of 4,096 downset/block puncture cases:

```js
const sub=(s,t)=>(s&t)===s;
let seed=91341;const R=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>16)%n;};
for(let k=0;k<256;k++){
 const B=8,H=4,T=Array.from({length:H},()=>{
   const top=Array.from({length:B},(_,i)=>i).filter(()=>R(3)===0);
   return Array.from({length:B},(_,i)=>i).filter(t=>top.some(u=>sub(t,u)));
 });
 const S=[...new Set(Array.from({length:5},()=>R(B)))],V=S.map(()=>1+R(15));
 for(let e=0;e<16;e++){
   const W=(s,v)=>T.reduce((w,L,a)=>w+((v>>a&1)&&!(e>>a&1)?L.filter(t=>sub(s,t)).length:0),0);
   const want=Math.min(...S.map((s,i)=>W(s,V[i])));let got=Infinity;
   for(let m=1;m<1<<S.length;m++){
    let total=0;
    for(let a=0;a<H;a++)if(!(e>>a&1))for(const t of T[a]){
     let b=0;for(let j=0;j<S.length;j++)if((m>>j&1)&&(V[j]>>a&1)&&sub(S[j],t))b^=1;
     total+=b;
    }
    got=Math.min(got,total);
   }
   if(got!==want)throw Error("downset footprint");
 }
}
console.log(4096);
```
