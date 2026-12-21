# One pooled bit at the full 8,192 cap, with an exact degree and modulus cutoff

Continue [Neményi's combined read at cap 4M](https://github.com/eliottcassidy2000/math/blob/1f4bb642b75ecdfd930735596bf8a9302d531f99/research/nemenyi-gilbreath-3977-pooled-sixth-moment-mod-four.md) on the inverse support of the isolated normalized-apex flip at width 3,977. With M=1,155, keep the site residues mod M and the blockwise moments of degrees 0 through 3, not the blockwise quartic. At the **full certified cap 8,192**, one pooled bit still suffices:
```
C₄ + 6 C₅ + 4 C₆ changes by 8M mod 16M.
```
Here C_j is the pooled binomial moment across exactly the thirteen forced eight-gap blocks. This is minimum degree (6) among such pooled linear moment reads, and at degree 6 the least dyadic modulus in M-units is **16**. At cap 4M the least modulus is instead **4**, achieved by C₅+C₆. These are tests for this isolated difference, not general apex decoding or a test of prime adjacency.

## Full-cap positive certificate

Take the tape difference divided by M on each forced block. Its eight coefficients are odd and lie between −7 and 7. The block moments force the difference polynomial to have a fourth-order zero at 1. Enumerate its first four odd coefficients, which determine the degree≤3 quotient on dividing by (1−X)^4, and test the other four. The fourteen profiles are seven pairs of signs. For the sign with negative first coefficient their local (C₄,C₅,C₆) coordinates are
```
(-20,-30,-16), (-16,-24,-14), (-12,-14,-6),
(-12,-22,-14), (-8,-12,-6),  (-4,-6,-4), (0,4,4).
```
Each gives 8 mod 16 under (1,6,4), and changing its sign preserves that residue. Translating a block by 8i adds 8i C₄ to C₅ and 8i C₅+binom(8i,2)C₄ to C₆; all these extra terms vanish in the combined read mod 16, since C₄ is divisible by four. Thirteen contributions give 8 mod 16. Thus the parity of the floor of the pooled read divided by 8M flips. This uses only a single aggregate modular number, not separate quartic and sextic observations.

At cap 4M only the two sign-pairs with triples (−8,−12,−6) and (−4,−6,−4) occur. The sum C₅+C₆ gives 2 mod 4 on each, with all translation effects zero, so the corresponding lower-modulus read uses fewer residue digits than the earlier modulus-eight construction.

## Minimality

Degree ≤5 cannot work at any modulus: the [thirteen-block witness](https://github.com/eliottcassidy2000/math/blob/1f4bb642b75ecdfd930735596bf8a9302d531f99/research/nemenyi-gilbreath-3977-pooled-sixth-moment-mod-four.md) already matches all pooled moments through degree five at the smaller cap 4M. At that cap every degree≤6 moment difference is even, ruling out modulus 2.

For the full cap, all C₄,C₅,C₆ values in the table are translation-invariant mod 8: the only possibly relevant drift is binom(8i,2)C₄, which is already zero. For a single fixed linear read to send every isolated-flip difference to 4 mod 8, each block must have the same residue for every available profile and sign, since we can change just that block independently. Each of these residues is 0 or 4; translation invariance and the odd block count force it to be 4 in every block. All seven sign-pairs really are locally realizable at the actual site residues: all actual least representatives are ≤75 in this stretch, and 7M+75<8,192, by the [residue replay](https://github.com/eliottcassidy2000/math/blob/abd9efd27ab11e405802590fde1e3ed967de19f6/research/fermat-gilbreath-3977-quartic-block-and-pooled-quintic.md).

Let the weights be x,y,z on C₄,C₅,C₆. The (0,4,4) profile forces y+z odd. The (−8,−12,−6) profile forces 2y+z≡2 mod 4, hence z even and y odd. But (−4,−6,−4) then gives a nonzero residue mod 4, contradicting a value of 4 mod 8. Moduli 2 and 4 would embed as half-modulus readouts into modulus 8 by scaling, so they fail too. The argument proves the stated minimum among half-modulus toggles, not among every conceivable nonlinear modular statistic.

The [Prouhet phase-bank lift](https://github.com/eliottcassidy2000/math/blob/bfadd38d7e2885403d4c0b1a97bdece6aa9d4bd3/research/weil-pell-subgroup-bank-prime-power-prouhet-detuning.md) keeps the same quotient grid while changing the digit signs, a parallel with lifting the Pascal parity constraint to moments. The [full capped-prime inverse](https://github.com/eliottcassidy2000/math/blob/2fba1697604b9470ff41711f350908827faf1c77/research/littlewood-gilbreath-3977-isolated-apex-moment-obstruction.md) supplies the named support, and the [mixed-clock Smith precision](https://github.com/eliottcassidy2000/math/blob/b344c4886a8515ca5e7a2efce974a010ddafe990/research/weil-riesel-mixed-clock-equivariant-smith-layers.md) is a different example where raising the residue precision is essential. The original prime-2 wall needs no appended reads in the bounded certificate.

```js

const bin=(n,k)=>k<0||k>n?0:Array.from({length:k},(_,i)=>[n-i,i+1]).reduce((a,[v,w])=>a*v/w,1);
function profiles(B,d=4){
 const P=[];const Q=new Array(8-d),f=Array.from({length:d+1},(_,i)=>bin(d,i)*(i&1?-1:1));
 const odd=Array.from({length:B+1},(_,i)=>2*i-B);
 function rec(j){if(j<Q.length){for(let a of odd){Q[j]=a;for(let k=0;k<j;k++)Q[j]-=Q[k]*f[j-k];rec(j+1);}return;}
 let a=Array.from({length:8},(_,i)=>Q.reduce((a,q,j)=>a+(f[i-j]||0)*q,0));if(a.every(x=>Math.abs(x)<=B&&x%2))P.push(a);
 }rec(0);return P;
}
function vectors(B,k,d=4){
 let P=profiles(B,d);
 let grids=[];for(let h=0;h<13;h++)grids.push(P.map(a=>Array.from({length:k-d+1},(_,e)=>a.reduce((s,x,j)=>s+x*bin(j+8*h,e+d),0))));
 return grids;
}
function find(B,k,S,d=4){
 let Z=2**S,half=Z/2,G=vectors(B,k,d),w=Array(k-d+1).fill(0),res=[];
 let r=U=>U.reduce((a,x,i)=>a+x*w[i],0)&(Z-1);
 function dfs(i){
  if(i<w.length){for(let j=0;j<Z;j++){w[i]=j;dfs(i+1);}return;}
  let total=0;for(let A of G){let a=r(A[0]);if(a!==0&&a!==half)return;
    for(let p of A)if(r(p)!==a)return;total^=a;
  }if(total===half&&res.length<6)res.push(w.slice());
 }dfs(0);return res;
}

for(const [B,n] of [[3,4],[5,8],[7,14]])if(profiles(B).length!==n)throw Error("profiles");
for(const [B,S,w0] of [[3,2,[0,1,1]],[5,4,[1,6,4]],[7,4,[1,6,4]]]){
 const z=2**S, g=vectors(B,6), h=z/2;
 if(g.some(A=>A.some(v=>((v.reduce((s,x,i)=>s+x*w0[i],0)%z+z)%z)!==h)))throw Error(B);
 if(S>1&&find(B,6,S-1).length)throw Error("smaller modulus");
}
const A=[-1,1,3,-3,-3,3,1,-1],B=[-1,3,-3,1,1,-3,3,-1];
const a=[A,B,A.map(x=>-x),B.map(x=>-x)];
const flat=[..."0002222212001"].flatMap(i=>a[+i]);
if(Array.from({length:6},(_,i)=>flat.reduce((s,x,j)=>s+x*bin(j,i),0)).some(x=>x))throw Error("degree five tie");
```
