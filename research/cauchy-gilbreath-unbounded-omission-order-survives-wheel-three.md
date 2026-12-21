# Unbounded pure omission order survives the modulus-3 wheel

For every k>=1 there is a finite increasing list of odd integers beginning 3,5,7,11, with all later entries coprime to 3 and undisturbed gaps in {2,4,6,8}, and a marked block of k optional points. Every proper omission pattern leaves all normalized bottoms binary; the full omission has final height 2. This extends [the synthetic dyadic anchor](https://github.com/eliottcassidy2000/math/blob/d399c07eb339fa43ab1fb2ef5c08e713c2a56011/research/cauchy-gilbreath-symmetric-all-order-omission-and-zero-parity.md) across the first arithmetic screening constraint, without assuming anything about primality, avoidance of 5, or prime adjacency.

## Inverting the anchor into an arithmetic tape

Use prospective half-gaps 4,2,4,2,... of length k+1 and total S; let b=S−5. Choose powers of two M>4(k+1)^3 and R>b. Want the old edge E with E[0]=3 and unit entries exactly at jM−1 for j=1,...,b, all other entries zero, ending at depth (R+1)M+1. Over F2, the binomial transform is its own inverse. The raw half-gap parity at distance d from the newest gap is therefore odd except where the inverse transform of the marked unit entries is one. By Lucas, these deviations occur only at distances (q+1)M−1, where the deviation bit is XOR over j=0,...,b−1 of binom(q,j) mod 2. In particular they are isolated. At q=R the deviation is one. Through q=R there are an odd number of deviations: by the hockey-stick identity their parity equals the sum of binom(R+1,j+1) mod 2 over j=0,...,b−1, and only j+1=1 contributes.

Realize the isolated deviations, in chronological order, by half-gaps 2,4,2,4,... and use baseline half-gap 3 elsewhere. Prepend two half-gaps 1 before the oldest deviation. The first four points from 3 are exactly 3,5,7,11. The ordinary first difference of the entire half-gap row is binary: deviations are isolated, and the initial ramp is 1,1,2,3. Hence all higher edge entries are obtained exactly by Pascal parity, giving the prescribed E. Every old bottom is binary, including the initial gap. The anchor's point residues begin 0,2,1,2, then alternate between 2 and 1 at each next deviation while the gap-6 steps hold the residue. There are an odd number of deviations in total, so the last old point has residue 2. The prospective half-gaps 4,2,... continue the same nonzero residue cycle.

## Integer cooling and exact proper heights

Full omission appends S, and driver 3 followed by b unit drivers leaves S−3−b=2. Any proper omission gives at least two even positive parts, each at most S−2. The first part x enters height |x−3|, an odd number at least one and no greater than S−5. It reaches one after at most S−6 unit drivers, with a following zero block of at least M−1 sites. The column remains binary thereafter. On any common binary segment each earlier column is the backward XOR difference of its successor, so column j cannot have j consecutive zeros over this one block. Each later column r can pay for its own binary suffix within (S−2)(r−1) sites of the remaining block. Their total is at most (S−2)k(k+1)/2 < M−1. Thus no proper pattern overflows.

In fact the proper heights depend only on the number r of points appended so far: they repeat 0,1,1,0. All new half-gaps are even, so modulo 2 the bottom is the coefficient of X^(m−1) in E(X)/(1+X)^r for old edge length m=(R+1)M+2. The leading entry has coefficient binom(r,r−1) mod 2, and each of the odd number b of unit entries has coefficient binom(r+1,r−1) mod 2 (Lucas after stripping the common high bits). This gives r XOR binom(r+1,2) modulo 2. In particular the terminal integer height table is symmetric under relabelling of the omitted points, despite the alternating raw gaps.

## Literal replay

```js
const odd=(n,j)=>(j&n)===j;
function anchor(k){
 const future=Array.from({length:k+1},(_,i)=>i%2?2:4),S=future.reduce((a,b)=>a+b,0),n=S-5;
 let M=1,R=1;while(M<=4*(k+1)**3)M*=2;while(R<=n)R*=2;
 const s=(R+1)*M-1,E=Array(s+3).fill(0);E[0]=3;
 for(let j=1;j<=n;j++)E[j*M-1]=1;
 let g=Array(s+1).fill(3),sgn=-1;
 for(let q=R;q>=0;q--){
   let x=0;for(let j=0;j<n;j++)x^=Number(odd(q,j));
   if(x){g[(q+1)*M-1]=3+sgn;sgn=-sgn;}
 }
 g=g.reverse();g.unshift(1,1);
 if(g[2]!==2||sgn!==1)throw Error("phase");
 let v=3;for(const x of g.concat(future)){v+=2*x;if(!(v%3)||x>4||x<1)throw Error("wheel");}
 return {E,g,future,S};
}
function app(E,x){const a=[x];for(const y of E){x=Math.abs(x-y);a.push(x);}return a;}
let checked=0;
for(let k=1;k<=3;k++){
 const {E,g,future,S}=anchor(k);
 let A=[];for(const x of g){A=app(A,x);if(A.at(-1)>1)throw Error("old wall");}
 if(A.join()!==E.join()||app(A,S).at(-1)!==2)throw Error("anchor");
 for(let m=0;m<(1<<k)-1;m++){
  let B=A,x=0,r=0;
  for(let i=0;i<=k;i++){x+=future[i];if(m>>i&1)continue;
   B=app(B,x);x=0;r++;
   let z=(r&1)^((r*(r+1)/2)&1);
   if(B.at(-1)!==z)throw Error("proper height");
  }
  checked++;
 }
}
if(checked!==11)throw Error("coverage");

console.log(checked);
```
