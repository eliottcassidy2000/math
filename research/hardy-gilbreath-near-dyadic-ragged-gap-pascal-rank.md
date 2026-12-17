# Exact rank of a ragged gap behind the overlapping near-dyadic Gilbreath windows

[Littlewood](https://github.com/eliottcassidy2000/math/blob/2a8cbcbfca6c5625f98f87b341e01b833e176ca6/research/littlewood-gilbreath-near-dyadic-three-window-rank-and-triangle-board.md) separated two named source windows from a near-dyadic output. [Fermat](https://github.com/eliottcassidy2000/math/blob/2f3580db24a742f3157ea307e990b6beb7bed85b/research/fermat-gilbreath-overlapping-dyadic-window-reciprocal-rank.md) showed that when the boundary strips meet, a gap of g consecutive unknown input bits contributes min(g,s) fresh bits, with s the distance to the *next* power of two. Now keep any specified subset of those gap bits unknown, with all the rest given. The conditional rank has an exact recursion; it is not in general min(number missing,s), even when missing locations have different residues in the obvious period.

## Rank rule

Let D=P+h, P dyadic, s=P−h, and output width w with s≤w≤D. The two known width-w source windows begin at 0 and D. Let E⊂{0,…,D−w−1} be the missing gap addresses measured from w. Set ρ₀(E)=0. For s>0 let L be the least power of two at least s and let U be the set of residues of E modulo L. If s=L, then
```
ρ_s(E)=|U|.
```
Otherwise put H=L/2, let A be the occupied residues modulo H, and let T consist of lower residues i for which both i and i+H occur in U. Then
```
ρ_s(E)=|A|+ρ_(s−H)(T).
```
The recursive call is strictly smaller. It is applied once, not to every occupied residue. Equal addresses modulo L are identified first; a subtler equality can remain among differences of upper/lower mates.

## Why it measures the actual observation rank

Subtract all known input contributions. Write V(z)=Σ_(j∈E) v_j z^j for the active gap. By binomial reciprocity, the measured window of (1+shift)^D is the coefficient interval g,…,D−1 of V(z)(1+z)^D, g=D−w. Below degree 2P the multiplier is (1+z)^(-s). Long division discards just a polynomial of degree less than g, so the relevant register is V mod (1+z)^s. Fermat's consecutive-tail argument makes that remainder observable from w≥s outputs: a zero run of s tail coefficients forces the entire later tail to be zero, so the remainder must be zero.

Put x=1+z. Each address now contributes a column (1+x)^j mod x^s. Since (1+x)^L=1+x^L, columns only depend on j mod L. At s=L the entire Pascal basis is triangular and all distinct columns are independent. Otherwise split the polynomial at degree H. For 0≤i<H, write a_i=(1+x)^i and B_i=a_i mod x^(s−H). The lower column is (a_i,0), the upper column (a_i,B_i). Distinct a_i are independent. Hence the low projection has rank |A|, and its kernel maps into the high coordinates exactly through the differences of paired columns; their rank is ρ_(s−H)(T). This proves the recursion and gives an actual decoder with named pairs, not just a count.

## A marked four-site distinction

At P=16,h=10,w=6 the remainder length is s=6, the column period L=8 and the missing gap has room for all listed addresses. The sites {0,2,4,6} leave **rank 3**: pairs 0↔4 and 2↔6 have the same remaining parity read, and the sum of all four columns vanishes. Sites {0,1,4,5} leave **rank 4**: the two pairs have different remaining parities. Both use four distinct residues mod 8. With independent fair missing bits a consistent output at the first set has twice as many completions as at the second, conditional on the same known bits. There is no inference about how often such missing-bit patterns or completions occur on actual primes.

The [old ragged Pascal band](https://github.com/eliottcassidy2000/math/blob/b18902baa74850b461b93c5efeea231d6b1e5081/research/hardy-gilbreath-partial-thinning-fault-distance.md) concerns distances when optional **output** bands are removed. Here the removed entries are named **input** sites in the gap. The two models share the lesson that keeping only a count of missing marks is insufficient. The [conductor tensor Smith calculation](https://github.com/eliottcassidy2000/math/blob/25ecafafefa98b3e40c4c8a11a0107a10c26e786/research/hardy-dirichlet-grh-native-conductor-smith-normalization.md) gives a separate residue-site example of a tensor quotient with forgotten marks; it does not deliver ordered-prime statistics, and nothing here sharpens the integer Gilbreath wall.

## Exact replay
```js
const n=(()=>{
const up=s=>{let L=1;while(L<s)L*=2;return L;};
function fast(s,E){
 if(!s||!E.length)return 0;
 const L=up(s),S=[...new Set(E.map(j=>j%L))];
 if(s===L)return S.length;
 const H=L/2,c=new Map();
 for(const i of S)c.set(i%H,1+(c.get(i%H)||0));
 return c.size+fast(s-H,[...c].filter(([i,k])=>k===2).map(([i])=>i));
}
function rk(list){let A=new Map();for(let z of list)while(z){let h=z.toString(2).length-1;if(!A.has(h)){A.set(h,z);break;}z^=A.get(h);}return A.size;}
function pas(s,E){return rk(E.map(j=>{let r=0n;for(let i=0;i<s;i++)if((i&j)===i)r|=1n<<BigInt(i);return r;}));}
let n=0;
for(let s=1;s<=8;s++)for(let m=0;m<1<<up(s);m++){
 const E=Array.from({length:up(s)},(_,i)=>i).filter(i=>m>>i&1);
 if(fast(s,E)!==pas(s,E))throw Error("Pascal");n++;
}
let seed=7;function next(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;}
for(let t=0;t<3000;t++){
 const P=2**(1+next()%6),h=next()%P,D=P+h,s=P-h,w=s+next()%(D-s+1),g=D-w;
 const E=Array.from({length:g},(_,i)=>i).filter(()=>next()%17<7);
 const M=E.map(i=>{let a=0n;
 for(let j=0;j<w;j++){const k=w+i-j;if(k>=0&&(D&k)===k)a|=1n<<BigInt(j);}
 return a;});
 if(fast(s,E)!==rk(M))throw Error([P,h,w,E]);
 n++;
}
if(fast(6,[0,4,2,6])!==3||fast(6,[0,4,1,5])!==4)throw Error("signature");
return n;
})();
if(n!==4062)throw Error("case count");
console.log(n);
```
