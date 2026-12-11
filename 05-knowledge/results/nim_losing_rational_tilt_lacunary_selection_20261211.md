# Which rational slopes support losing Nim triples?

**Exact parity law.** Let p/q>1 be reduced, put g=gcd(p−q,2q), and write A=(p−q)/g, B=2q/g. There exist pairwise distinct positive heaps a,b,z with a XOR b XOR z=0 and q(a+b)=pz **if and only if A+B is odd**. In residue language: opposite-parity p,q always work; when both are odd, they work exactly when p≡q mod 4. For example 5/3 and 3 fail, while 7/3 and 5 work.

**Simultaneous selection.** Fix h≥2. Take any nonempty countable set S of reduced rational slopes λ=p/q≥1 with p+2q>h, satisfying the parity law when λ>1, and any disjoint countable set F of forbidden positive real slopes. There is one lacunary B_h set containing infinitely many losing Nim triples at every slope in S, and only finitely many ordinary hits |a+b−λz|≤1 at each slope in F. The selected hits are exact except at 2, where a+b−2z=−1. This sharpens the [countable tilt-selection construction](./fermat_erdos41_countable_real_tilt_selection_20261211.md) in a different direction: the triple is an actual losing position on the integer heaps, not just a linear equation. No claim is made about irrational Nim targets, approximate parity-obstructed rationals, or the positive lower-density problem.

## Binary construction and obstruction

By [Bouton’s criterion](https://webdocs.cs.ualberta.ca/~hayward/cgt/asn/bouton1901.pdf), the third heap in a losing triple is z=a XOR b. Put c=a AND b. Then a+b=z+2c and c AND z=0; conversely these masks give losing triples by assigning each bit of z to either a or b:
    
    a=c+s, b=c+(z XOR s), where s is any submask of z.

Exact tilt p/q reduces to c=An,z=Bn. If A and B are both odd, An and Bn have the same lowest set bit for every positive n. Otherwise D=A+B is odd. For d=ord_D(2), let n=(2^(md)−1)/D for any m≥1. The sum An+Bn is a binary word of all ones. Adding two integers to such a word cannot generate a carry: the first carry, if any, would write zero into a digit required to be one. Hence c AND z=0. The bits of z repeat a fixed nonzero d-bit word m times, giving exponentially many splits as m grows. Only at most three splits can create a heap equality, so large m gives positive distinct heaps. At λ=1 use c=0,z=2^m−1 and exclude the two zero-heap splits. At λ=2, exact hits are losing positions but violate B_2. For residual −1 take c=2²+2⁴+⋯+2^(2m), z=2c+1, so the masks are still disjoint. Residual +1 cannot work: z=2c−1 has a one at the least set bit of c.

## Preserving lacunarity and avoiding unwanted hits

At a selected stage, the displayed masks give a line parameter increasing with m and a split parameter s taking an unbounded number of distinct integer values for each m. For fixed slope, the two parameters give the full two-dimensional affine plane q(a+b)−pz=r, where r is 0 or −1. They do not populate a positive-area strip, but they have the exact avoidance property needed. A finite bank of affine strips with normals not proportional to (q,q,−p) cannot cover these candidates: if a strip has nonzero split coefficient, it forbids a bounded number of integer s values at any fixed m; if it has zero split coefficient, it forbids only finitely many m because the line parameter tends monotonically to infinity. At λ=1 the bad small-heap constraints exclude only finitely many split values for each fixed lower cutoff. At all other slopes the common mask c tends to infinity. Thus arbitrarily large admissible blocks survive every finite bank.

Schedule each selected slope infinitely often. Choose three new heaps in a surviving block. Maintain the short-affine-relation invariant from the linked paper: every equation c·heaps=k with integer coefficients, norm ∑|c_i|+|k|≤2h, restricts on each block to an integer multiple of that block’s primitive normal. At a new stage a non-proportional restriction is excluded by the strip argument. If it is proportional, remove that block and subtract its residual from k; the norm bound survives since the absolute residual is at most one per copy. A balanced relation proving a B_h violation cannot include two nonzero block restrictions, since each uses norm at least p+2q>h. A single nonzero block restriction is unbalanced unless the slope is 2, and at 2 its residual prevents an equality. The set is therefore B_h.

For the first j forbidden tilts at stage j, test every potential ordinary hit involving at least one of the three new heaps. Its new-block normal could be proportional to the selected normal only if all three heaps were new and the slopes matched, which is excluded. This adds only a finite bank of forbidden strips per stage, so each forbidden slope has only finitely many hits. One can also inherit the zero-Hausdorff-gauge conclusion for the *ordinary* infinitely-hit set by pushing the block minimum arbitrarily high at each stage. This preserves the dyadic template; it does not yield density.

The digitwise rule has only two independent operations: mark a bit as common to both heaps or send it to exactly one of them. The eventual repeating mask is a concrete finite binary clock driven by the odd modulus A+B, contrasting with the actual-site observer thread: here imposing the physical bit constraint creates a parity obstruction that abstract rational-plane selection does not detect.

## Exact replay

```js
const q=(function(){

const gcd=(a,b)=>b?gcd(b,a%b):a;
const abs=x=>x<0n?-x:x;
function masks(p,q,m){
 if(p===q)return [0n,(1n<<BigInt(m))-1n,0n];
 if(p===2n*q){const c=((1n<<BigInt(2*m+2))-4n)/3n;return [c,2n*c+1n,-1n];}
 const g=gcd(p-q,2n*q),A=(p-q)/g,B=2n*q/g,D=A+B;
 if(!(D&1n))throw Error("parity obstruction");
 let d=1,r=2n%D;while(r!==1n){r=2n*r%D;d++;}
 const n=((1n<<BigInt(m*d))-1n)/D;
 return [A*n,B*n,0n];
}
function verify(A,h){
 const sums=new Set();
 function step(start,k,v){if(!k){if(sums.has(v))return false;sums.add(v);return true;}
 for(let i=start;i<A.length;i++)if(!step(i,k-1,v+A[i]))return false;return true;}
 return step(0,h,0n);
}
const F=[[3n,1n],[3n,2n],[7n,5n]];
function forbidden(A){
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=0;k<A.length;k++)if(k!==i&&k!==j)
  if(F.some(([p,q])=>abs(q*(A[i]+A[j])-p*A[k])<=q))return true;
 return false;
}
const results=[];
for(const [h,schedule] of [[2,[[1,1],[2,1],[7,3],[1,1]]],[3,[[2,1],[5,2],[7,3],[2,1],[9,5]]],[5,[[5,2],[7,3],[9,5],[5,2]]]]){
 let A=[], stages=[];
 for(const [p,q] of schedule.map(x=>x.map(BigInt))){
  let accepted=false;
  for(let m=2;m<50&&!accepted;m++){
   const [c,z,res]=masks(p,q,m);
   if(c&z)throw Error("mask overlap");
   const cutoff=A.reduce((u,v)=>u>v?u:v,0n)*10n;
   for(let s=z;;s=(s-1n)&z){
    const a=c+s,b=c+(z^s),B=[a,b,z];
    if((a^b^z)!==0n||q*(a+b)-p*z!==res)throw Error("arithmetic");
    if(new Set(B).size===3&&B.every(x=>x>cutoff)&&verify([...A,...B],h)&&!forbidden([...A,...B])){
       A.push(...B);stages.push({bits:z.toString(2).length,m});accepted=true;break;
    }
    if(s===0n)break;
   }
  }
  if(!accepted)throw Error("could not find next stage");
 }
 results.push({h,stages});
}
let exactSlopes=0,obstructions=0;
for(let p=2n;p<36n;p++)for(let q=1n;q<p;q++)if(gcd(p,q)===1n&&p!==2n*q){
 const g=gcd(p-q,2n*q),A=(p-q)/g,B=2n*q/g;
 if((A+B)&1n){const [c,z]=masks(p,q,2);if((c&z)||2n*q*c!==(p-q)*z)throw Error("exact slope");exactSlopes++;}
 else{if(!((A&1n)&&(B&1n)))throw Error("odd pair");for(let n=1n;n<=32n;n++)if(((A*n)&(B*n))===0n)throw Error("lowest bit");obstructions++;}
}
return {results,exactSlopes,obstructions};
})();
if(q.exactSlopes!==317||q.obstructions!==65||q.results.length!==3)throw Error("unexpected checks");
console.log(q);
```
