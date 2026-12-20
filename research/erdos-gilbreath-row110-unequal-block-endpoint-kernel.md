# Four endpoints decide mixed-width Gilbreath parity collisions

[The adjacent-pair threshold](https://github.com/eliottcassidy2000/math/blob/eb4897e6b0af79bdd142c2094bd6311a2ada27e1/research/nemenyi-gilbreath-sharp-mixed-adjacent-pair-parity-alias.md) and [movable equal-width blocks](https://github.com/eliottcassidy2000/abstract-structures/blob/0cda0c26223fb98a53594dcecfa85d1356270248/abstract-concepts/gilbreath-parity-seed-unanchored-equal-width-blocks.md) ask when an all-bit flip on a union of blocks leaves the seed parity unchanged. Two blocks of **unequal** widths can make a collision that neither width permits alone. At depth 110 on a 128-phase tape, widths 65 and 31 work: flip [0,65) and [97,128) within each phase. The unequal-width minimum is 32 changed sites per phase, and a positive gap between the two blocks inside the phase does not raise it.

## Four endpoint criterion at every depth

Let P be the least power of two at least the seed depth d on a raw tape with at least one full phase, repeated across the tape. Modulo two, the fold is 1+S. An input phase polynomial W is invisible at depth d exactly when it is divisible by (1+X)^(P−d), since X^P−1=(1+X)^P. This is also the ordinary finite-row condition for N a multiple of P and N>d: the cyclic depth-d output satisfies the order-(P−d) zero recurrence, so P−d consecutive verified zero output bits determine it. Conversely any collision is P-periodic by applying another P−d folds.

For two disjoint blocks [a,b), [c,e) within a phase, multiplying W by 1+X gives just the four endpoint monomials X^a+X^b+X^c+X^e. This includes the endpoint P and permits coincident endpoints to cancel. Set T=P−d+1. For T≥2 let m be the largest power of two strictly below T. Group endpoints by residue modulo m; all multiplicities have to be even because the target contains 1+X^m. In group r, keep the bit indicating whether an odd number of its endpoints lie in the upper half modulo 2m (bit m set). Modulo (1+X)^(2m), the endpoint polynomial is then (1+X^m) times the sum of the kept X^r. There are at most two kept residues. Zero residues always pass; one always fails; two x,y pass exactly when the largest power of two dividing |x−y| is at least T−m. For T=1 all such endpoint polynomials are automatically even. The criterion follows because replacing any exponent by its residue mod 2m does not change the polynomial below degree 2m in 1+X.

At depth 110, m=16 and T−m=3. If unequal widths total less than 32, matching endpoints modulo 16 within the original blocks is impossible (each width would be a positive multiple of 16). Matching across the two blocks in the same direction would require widths differing by 16, so exactly one of the two matched pairs straddles opposite halves mod 32. Matching across in the opposite direction would require a total width of 16 and gives the same single surviving residue. Both fail. At total 32, any unequal partition x+e=32 has a strictly separated witness: [0,x) and [x+32,64), whose endpoint polynomial vanishes modulo (1+X)^32. The exhaustive replay counts 99 placements for each ascending unequal width pair (x,32−x) with x not divisible by 4, and 246 when x=4,8,12, counting ordered positions with positive gap and smaller block first.

For widths 65 and 31 at starts 0 and 97 the endpoint polynomial reduces cyclically to X^65(1+X^32), exactly explaining the collision. Two width-65 blocks do not fit in one phase, and one width-65 block has a zero endpoint polynomial only to order one. The mixed example concerns seed parity alone, not a feasible alternate positive-prime tape or equality of integer seed heights.

```js
function ok(a,b,c,d,T=19){
  let m=1;while(m*2<T)m*=2;
  let odd=new Set,upper=new Set;
  for(const x of [a,b,c,d]){const r=x&(m-1);if(odd.has(r))odd.delete(r);else odd.add(r);
   if(x&m){if(upper.has(r))upper.delete(r);else upper.add(r);}
  }
  if(odd.size)return false;
  if(!upper.size)return true;
  if(upper.size!==2)return false;
  const [x,y]=upper,dx=Math.abs(x-y);return (dx&-dx)>=T-m;
}
function count(P,T,b,e){
 let n=0,w=null;
 for(let a=0;a<=P-b-e;a++)for(let c=a+b;c<=P-e;c++)if(ok(a,a+b,c,c+e,T)){n++;if(!w)w=[a,c];}
 return [n,w];
}

const M=(1n<<128n)-1n;
function direct(a,b,c,d){
 let v=((1n<<BigInt(b-a))-1n)<<BigInt(a);
 v^=((1n<<BigInt(d-c))-1n)<<BigInt(c);
 for(let s=1;s<=64;s*=2)if(s&110)v^=((v<<BigInt(s))&M)|(v>>BigInt(128-s));
 return v===0n;
}
const hist=[];
for(let b=1;b<16;b++)for(let e=b+1;b+e<=32;e++){
 let n=0;
 for(let a=0;a<128-b-e;a++)for(let c=a+b+1;c<=128-e;c++){
  const z=ok(a,a+b,c,c+e);if(z!==direct(a,a+b,c,c+e))throw Error("direct disagreement");n+=+z;
 }
 if(b+e<32&&n)throw Error("minimum");
 if(b+e===32){if(n!==(b%4===0?246:99))throw Error("count");hist.push(n);}
}
if(hist.length!==15||hist.reduce((a,b)=>a+b)!==1926||
 !ok(0,65,97,128)||!direct(0,65,97,128))throw Error("mixed census");
```
