# The first activation surplus has a sharp uniform balance threshold

[Riemann's positive-density transfer certificate](https://github.com/eliottcassidy2000/math/commit/9ff4856a0604aaa2ed881d78387594f361fdffb6) proves eventual exact balance for the first surplus k=r+2 once n≥8(r+1)+2. The exact threshold for every r≥12 is much smaller: **the last exception is n=2r+8, and balance is unique for every n≥2r+9**.

In fact for r≥12 and n=2r+s≥2r the full unordered optimum is as follows. The table lists the widths other than two; pad each list with twos to obtain r layers.

| s | Optimal non-two widths |
|---:|---|
| 0 | (1,1,1,5) or (1,1,1,1,6) |
| 1 | (1,1,5) or (1,1,1,6) |
| 2 | (1,5) or (1,1,6) |
| 3 | (5) or (1,6) |
| 4 | (6) |
| 5 | (7) |
| 6 | (3,7) or (8) |
| 7 | (3,3,7) |
| 8 | (3,3,3,3,6) or (3,3,3,7) |
| ≥9 | the unique balanced profile |

The first permanent-balance totals n for r=3,…,11 are respectively **28,24,25,27,27,29,31,34,36**. These statements concern exactly r+2 activations, not the dense omission end or the Hermite window.

## The score reduces to a product times one quadratic

For widths w_i and exactly r+2 active ports, success means one layer receives three and every other layer one. The accepted count is (∏w_i) T/6 with

    T = Σ_i (w_i−1)(w_i−2).

If an optimal list is unbalanced, let a be a largest width and b a smallest, with a−b≥2. Move one unit from a to b, write x=ab and d=a−b−1. The product contribution changes from x to x+d, and T changes from T to T−2d. Since the move cannot improve an optimum,

    T ≤ 2ab+2(a−b−1).                                  (1)

This is a direct finite transfer, not Schur concavity of the full coefficient function. The distinction matters because transferring between non-extreme layers need not improve the score.

If b≥3, even the contribution of one largest layer beyond the base b gives

    T ≥ r(b−1)(b−2)+(a−b)(a+b−3).

After subtracting this last term from the right side of (1), maximize the resulting quadratic in integer a. Its maximum is 2b²+4, so r≤(2b²+4)/((b−1)(b−2))≤11. For b≥4 this upper bound is at most 6. In particular r≥12 forces b≤2 at any unbalanced optimum.

Let s=n−2r, and f be the number of ones (zero for b=2). Every width above two contributes at least twice its surplus over two to T, and the largest contributes the extra (a−2)(a−3). Thus

    T ≥ 2(s+f)+(a−2)(a−3).

* If b=1, the right of (1) is 4a−4. The resulting inequality is 2(s+f)≤−a²+9a−10≤10, hence s+f≤5. In particular s≤4.
* If b=2, the right of (1) is 6a−6. The analogous bound is 2s≤−a²+11a−12≤18, hence s≤9.

Consequently the only possible large-r exceptions lie in a finite, r-independent list. For each s=0,…,9, enumerate f=0,…,max(0,5−s) and partitions of s+f into positive excess widths w_i−2. Fill with twos. The ranking is independent of r because the common factor 2^r cancels; every listed candidate fits once r≥12. The exact comparison below gives the table, including the unique balanced profile at s=9.

## Small layer counts

For r=3,…,6, the previously proved finite upper threshold n≥8(r+1)+2 suffices; the smaller cases are enumerated directly. For r=7,…,11, b≥4 has already been excluded. If b=3, convexity gives

    T ≥ 2r + 4(n−3r) + (a−3)(a−4).

Combining this with (1), whose right side is now 8a−8, gives 2r+4(n−3r)≤36, the maximum of −a²+15a−20 over integers a. For b≤2 use the bounds above. Thus the exact smaller-r search is finite as well.

The [March cuboid difference archive](https://github.com/eliottcassidy2000/math/commit/881e849eec0a4a57e055cfb1c4ea2c9b5f526fcf) separates positive binomial counts from an alternating difference transformation. Here taking the exact one-step difference of the few-activation count leaves only a signed quadratic. The measurable invariant is the fixed-cardinality successful-subset count; independent activation does not factor into the same optimization.

Replay: 209,601 full profiles in 278 finite cases, in addition to the r-independent certificate table. For r≥12 the displayed proof, not extrapolation of the finite profile census, certifies completeness.

```js
function g(s){
 let best=-1n,winning=[];
 for(let ones=0;ones<=Math.max(0,5-s);ones++){
  if(s>4&&ones)continue;
  function rec(a,x,lo){
   if(!x){
    let t=a.reduce((v,w)=>v+(w+1)*w,0),prod=a.reduce((v,w)=>v*BigInt(w+2),BigInt(t));
    const shift=14-ones-a.length;if(shift<0)throw Error("scale");prod<<=BigInt(shift);
    if(prod>best){best=prod;winning=[]}if(prod===best)winning.push([ones,a.map(w=>w+2)]);return;
   }
   for(let j=lo;j<=x;j++)rec(a.concat(j),x-j,j)
  }
  rec([],s+ones,1);
 }
 return {s,winning,best:String(best)};
}
function brute(n,r){
 let best=-1n,out=[],checks=0;
 function go(left,z,lo,L,pr,S){
  if(left===1){if(z<lo)return;const v=pr*BigInt(z)*BigInt(S+(z-1)*(z-2));checks++;if(v>best){best=v;out=[]}if(v===best)out.push(L.concat(z));return}
  for(let a=lo;a*left<=z;a++)go(left-1,z-a,a,L.concat(a),pr*BigInt(a),S+(a-1)*(a-2))
 }
 go(r,n,1,[],1n,0);return {out,checks};
}
function replay(){
 let cases=0,checks=0,last={},mismatch=[];
 for(let r=3;r<=16;r++){
  let lim=r<7?8*(r+1)+2:r<12?3*r+Math.floor((36-2*r)/4):2*r+10;
  for(let n=2*r;n<=lim;n++){
   let s=n-2*r;const {out,checks:x}=brute(n,r);checks+=x;cases++;
   const bal=Array.from({length:r},(_,i)=>Math.floor((n+i)/r));
   if(out.length!==1||String(out[0])!==String(bal))last[r]=[n,out];
   if(r>=7){
    const expected=s>=9?[bal]:g(s).winning.map(([one,wide])=>Array(one).fill(1).concat(Array(r-one-wide.length).fill(2),wide));
    if(String(out.map(String).sort())!==String(expected.map(String).sort()))mismatch.push({r,n,out,expected});
   }
  }
 }
 return {cases,checks,last,mismatch};
}
console.log(Array.from({length:10},(_,s)=>g(s)));
console.log(replay());
```
