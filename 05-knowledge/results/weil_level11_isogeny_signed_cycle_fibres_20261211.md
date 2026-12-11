# Which level-11 triangle cycles split across the 5-isogeny?

At p=31, [Riemann's fixed-state comparison](https://github.com/eliottcassidy2000/math/commit/1d4ff143b766f31f4db1caeb043ffa1e527d4a96) distinguishes 11.a3 from 11.a2 with the signed triangle palette E[5^m]/{±1}, even though the Paley trace agrees. Here is the **individual cycle fiber law** for the actual degree-five map 11.a3→11.a2. The degree is recorded in the [11.a isogeny matrix](https://www.lmfdb.org/EllipticCurve/Q/11/a/#isogeny_matrix) (curves 2 and 3).

Choose the compatible coordinates below. A nonzero target y=(y₁,y₂) modulo 5^m, up to sign, has depth n=min(v₅(y₁),v₅(y₂)), with valuations truncated at m. Its Frobenius cycle has length L=5^(m−n−1).

* If y₂ is a unit, the cycle is **not in the image**.
* If 5 divides y₂ and (y₁+y₂)/5^n is nonzero modulo 5, the whole target cycle lifts to **one cycle of length 5L**.
* If 5 divides y₂ and the leading sum vanishes modulo 5, it lifts to **five cycles of length L**.

The zero state has three fixed signed lifts. The leading-sum test is well-defined on the signed orbit; changing sign preserves vanishing, and Frobenius on the target is the identity mod 5 after dividing by its depth.

## Actual compatible matrices

Use Riemann's source companion matrix and change source coordinates from (x₁,x₂) to (x₁+x₂,x₂). The matrices become
```
A = [[1,-25],[1,6]],    B = [[1,-5],[5,6]],    D = diag(1,5).
```
They satisfy BD=DA. This intertwiner represents the actual degree-five isogeny up to a Frobenius-equivariant target basis change. Indeed the inverse image of the target Tate lattice is an index-five superlattice of the source Tate lattice. Such an invariant superlattice corresponds to an invariant line in (1/5)Λ/Λ. The source mod-5 nontrivial unipotent has exactly one invariant line. Thus both the displayed intertwiner and the rational degree-five isogeny pull the target lattice back to the same superlattice. Composing one with the other's rational inverse gives an integral invertible target map commuting with B.

## Read the clock on a fiber

All Frobenius orbit lengths are powers of five because the mod-5 actions are unipotent. No nonzero orbit identifies a vector with its negative: F^k+I is invertible mod 5. Using the [fifth-power factorization](https://github.com/eliottcassidy2000/math/commit/1d4ff143b766f31f4db1caeb043ffa1e527d4a96), F^k−I=(F−I)5^(v₅(k))U with U an integral unit matrix commuting with F. Thus the precise period of x is 5^max(0,m−v₅((F−I)x)), where the valuation of a vector is its lower coordinate valuation.

On B, (B−I)/5 is a unit matrix, so the length at depth n is L. On any lift x of a nonzero target of D,
```
(A−I)x = (−5 y₂, y₁+y₂) mod 5^m.
```
If the leading sum does not cancel this vector has valuation n; if it cancels then y₂ has valuation n and the displayed vector has valuation n+1, truncated at m. Every lift therefore has the same length, either 5L or L. A nonzero signed target state in the image has exactly five signed preimages, so only the two listed cycle decompositions are possible. For y=0 the order-five kernel is fixed pointwise and quotienting it by negation gives three classes.

## Exact counts by depth

At depth zero there are 10·5^(m−1) missing target cycles and 2·5^(m−1) fused target cycles, no split cycles. At any depth 1≤n≤m−1, with r=m−n, there are 10·5^(r−1) fused and 2·5^(r−1) split target cycles, all in the image. To count, reduce y/5^n mod 5, count nonzero leading vectors with the stated unit or cancellation condition, multiply by 5^(2r−2), then divide by 2·5^(r−1) for sign and cycle length.

At m=2 the 73 target cycles break into 50 missing, 20 fused, two split, and the zero cycle. This literal degree-five map distinguishes fibers that the aggregate return counts merge. It is a finite 5-state torsion-palette comparison, not a construction of an absolute shtuka or an unmarked tournament classification.

## Archive draws

* [Relative level-11 Tate torsion](https://github.com/eliottcassidy2000/math/commit/4693d1729851c76dfa741ed17b804d56ebc588e6): separate the actual integral lattice from an Euler factor.
* [Quotient voltage tours](https://github.com/eliottcassidy2000/math/commit/8e985fa75dcaa8b9598808a88cbb70765662d7dd): over one cycle, a lift either closes separately or winds through the whole finite fiber.
* [Self-converse two-cycle inverse](https://github.com/eliottcassidy2000/math/commit/c62aad43732ca55d1c10a3372d7ed9da7473218a): check that the sign quotient preserves cycle length instead of dividing all lengths by two blindly.

## Exact replay

Enumerates the signed cycles on both sides through 5^4 and checks every orbit fiber (2,332 target cycles).

```js
function test(m){
 const q=5**m,red=x=>(x%q+q)%q,idx=(x,y)=>x*q+y;
 function signed(x,y){return Math.min(idx(x,y),idx(red(-x),red(-y)));}
 function cycles(a,b,c,d){
  const id=new Int32Array(q*q).fill(-1),out=[];
  for(let i=0;i<q*q;i++){
   if(id[i]>=0)continue;
   const X=Math.floor(i/q),Y=i%q;if(signed(X,Y)!==i)continue;
   let x=X,y=Y,L=0,current=i;
   do{
    if(id[current]>=0)throw Error("not a permutation");id[current]=out.length;L++;
    [x,y]=[red(a*x+b*y),red(c*x+d*y)];current=signed(x,y);
   }while(current!==i);
   out.push([X,Y,L]);
  }
  return {id,out};
 }
 const A=cycles(1,-25,1,6),B=cycles(1,-5,5,6),lift=B.out.map(()=>[]);
 for(const [x,y,L] of A.out)lift[B.id[signed(x,red(5*y))]].push(L);
 const v=x=>{let n=0;for(;n<m&&x%5===0;n++,x/=5){}return n;};
 const hist={zero:0,missing:0,split:0,fused:0};
 for(let i=0;i<B.out.length;i++){
  const [x,y,L]=B.out[i],ls=lift[i],n=Math.min(v(x),v(y));
  const type=x===0&&y===0?"zero":y%5!==0?"missing":v(x+y)>n?"split":"fused";
  const expect=type==="zero"?[1,1,1]:type==="missing"?[]:type==="split"?[L,L,L,L,L]:[5*L];
  if(String(ls)!==String(expect))throw Error([m,x,y,L,type,ls]);
  if(type!=="zero"&&L!==5**(m-n-1))throw Error("period");
  hist[type]++;
 }
 const powers=Array.from({length:m-1},(_,i)=>5**i).reduce((a,b)=>a+b,0),t=5**(m-1);
 if(hist.zero!==1||hist.missing!==10*t||hist.split!==2*powers||hist.fused!==2*t+10*powers)throw Error(hist);
 return {m,q,source:A.out.length,target:B.out.length,hist,states:(q*q+1)/2};
}
[1,2,3,4].map(test);
```
