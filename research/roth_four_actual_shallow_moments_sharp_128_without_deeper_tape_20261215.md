# Four exact moments of actual odd shallow slips: the sharp 128 threshold

Combine the [actual three-moment criterion](https://github.com/eliottcassidy2000/math/blob/f8fb1375bad4ac60e24474ca8e5e300b11b77159/research/roth_actual_shallow_count_first_three_exact_cancellation_20261215.md) with the [full four-marked chart](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md). The latter's width is for arbitrary moment variables, not for cancellation by actual odd shallow slips.

For n positive variable odd slips and a fixed deeper tape 2v_j, let S=Σv_j and V_i=Σv_j^i. For n≥25, the first four power sums of the full normalized tape can vanish over Z₂ **iff**
```
n=8r,  S−2V₂ ≡ 4r (mod 8), and
15n + 16S + 56V₂ − 64V₃ + 16V₄ ≡ 0 (mod 128).
```
Necessity holds for every n. In particular with no deeper tape, the exact positive counts are all multiples of **128**, with witnesses in Z₂ and finite integer replays at any requested precision. Below that count, exact cancellation of the first three moments forces a nonzero fourth residue whenever n is not divisible by 128.

## The extra invariant is a product of four consecutive integers

Write the shallow values as 1+2z_i and let (Z,W,U,Q) be the first four moments of z. After the first three full moments are zero we have
```
Z=−4r−S;  W=2r+S−V₂;  U=−r−3(S−2V₂)/4−V₃.
```
For every z, Q's summand minus 2z³+z²−2z is z(z−1)(z+1)(z−2), a multiple of 8. The full fourth sum P₄ is n+8Z+24W+32U+16Q+16V₄. Therefore
```
P₄ ≡ n−24Z+40W+64U+16V₄
   = 15n+16S+56V₂−64V₃+16V₄ (mod 128).
```
This goes beyond the odd-count read mod 16. With n=16 and no deeper tape, Z=−8,W=4,U=−2. Among the z_i the odd count is 0 mod 8, but neither all even (U≠0 mod 8) nor all odd (W≠0 mod 8) is possible. Thus it is eight and the full fourth sum is actually 112 mod 256. For n divisible by 16 and no deeper tape, the forced mod-128 residue is 15n.

## Why the congruences suffice

Force Q by the full fourth equation, so 16(Q−2U−W+2Z) is the negative of the displayed forced residue expression. The two congruences give a target in Z₂⁴ with equal parities of Z,W,U, and Q−2U−W+2Z divisible by 8. These are the entire lattice conditions: the binomial moment coordinates are
```
Z, (W−Z)/2, (U−3W+2Z)/6, (Q−6U+11W−6Z)/24.
```
The conditions make these integral over Z₂. The vectors of binomial moments at the four values 1,2,3,4 form a unit-triangular matrix. Reduce the four binomial coordinates modulo 32, solve in that basis and represent each coefficient by a nonnegative integer modulo 32. This makes a finite ordinary tape with the target's moment vector mod 32 and hence the same label for Shannon's four-marked chart. His uniform 25-input chart now lifts that admissible label with the prescribed n. Substituting 1+2z gives the actual odd slips; no additional components of the deeper tape were changed.

There is a direct seed with no deeper slips. At n=128t choose k∈{8,16,24,32} with −k≡8t mod32; give 4 entries residue 2, and l=2 or 4 entries residue 3 according as k≡8 or 0 mod16. The other residues have counts n−k−4 (zero) and k−l (one). All four are positive. Its label (Z mod4,W mod8,2U−4Z+W mod16,Q−2W mod32) is (0,0,0,8t), the label of (−64t,32t,−16t,8t). Four marked entries then lift exactly. The replay below checks 31,232 additional lattice fixtures and lifts the first eight positive counts to 20 bits.

The [higher even-power register](https://github.com/eliottcassidy2000/absolute-shtuka/blob/baba0f36162ffb304899c723e9c5cf6bce5b53f9/notes/dyadic-moment-odd-count-higher-power-bank.md) observes occupancy; the previous [fixed-axis transport](https://github.com/eliottcassidy2000/absolute-shtuka/blob/97d3a7736da138f24e136d40dffc21aafc5c37b7/sources/project11-roth-prime-independent-fixed-axis-carry-repair.md) repairs a named carry without changing axes. The constrained affine slice here makes four-moment solvability different again, even though the four-marked inverse is available. No released Roth slot multiplicity, actual terminal weight, or cross-prime lattice is inferred.

```js
let nCases=0,nLifts=0;
const mod=(x,m)=>(x%m+m)%m;
for(let n=32;n<=512;n+=8)for(let v=0;v<512;v++){
 const a=[v&7,v>>3&7,v>>6&7], S=a.reduce((s,x)=>s+x,0),
 V2=a.reduce((s,x)=>s+x*x,0),V3=a.reduce((s,x)=>s+x**3,0),V4=a.reduce((s,x)=>s+x**4,0),r=n/8;
 const z=-4*r-S,w=2*r+S-V2,u=-r-3*(S-2*V2)/4-V3,q=-(n+8*z+24*w+32*u)/16-V4;
 const lattice=[z,w,u,q].every(Number.isInteger)&&mod(z-w,2)===0&&mod(z-u,2)===0&&mod(q-2*u-w+2*z,8)===0;
 const congruence=mod(S-2*V2-4*r,8)===0&&mod(15*n+16*S+56*V2-64*V3+16*V4,128)===0;
 if(lattice!==congruence)throw Error('criterion');nCases++;
}
for(let r=1;r<=8;r++){
 const N=128*r,k=32-(8*r)%32,l=k%16===0?4:2,c=4;
 const occ=[N-k-c,k-l,c,l];if(occ.some(x=>x<=0))throw Error('invalid seed');
 const Pow=rs=>[1n,2n,3n,4n].map(j=>rs.reduce((s,x)=>s+x**j,0n));
 const base=Pow([0n,1n,2n,3n]).map(()=>0n);
 for(let t=0;t<4;t++)for(let j=0;j<4;j++)base[j]+=BigInt(occ[t]-1)*BigInt(t)**BigInt(j+1);
 const moments=x=>Pow(x).map((v,j)=>v+base[j]),seed=moments([0n,1n,2n,3n]);
 const norm=vec=>{const [z,w,u,q]=vec.map((x,j)=>x-seed[j]); const a=[z,w,2n*u-4n*z+w,q-2n*w],m=[4n,8n,16n,32n]; if(a.some((v,j)=>v%m[j]))throw Error('not in chart');return a.map((v,j)=>v/m[j]);};
 const target=[-64n,32n,-16n,8n].map(x=>x*BigInt(r)), nt=norm(target);
 let x=[0n,1n,2n,3n];
 for(let b=0n;b<20n;b++){
   let found=null;
   for(let m=0;m<16;m++){
    const y=x.map((v,j)=>v+((m>>j&1)?4n<<b:0n));
    if(norm(moments(y)).some((v,j)=>(v-nt[j])%(2n<<b)!==0n))continue;
    if(found)throw Error('nonunique bit');found=y;
   }
   if(!found)throw Error('no chart lift');x=found;
 }
 if(moments(x).some((v,j)=>(v-target[j])%(1n<<20n)))throw Error('wrong lift');nLifts++;
}
console.log({nCases,nLifts});
```
