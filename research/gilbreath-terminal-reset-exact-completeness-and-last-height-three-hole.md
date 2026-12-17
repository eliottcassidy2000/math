# Exact terminal reset completeness and the last height-three hole

In the [anchored terminal reset problem](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md), the first prime through the next-to-last are held fixed, and only the final odd endpoint q varies. This note proves that the suffix inequalities are not just sufficient for the *entire* reset interval: they are necessary, and any violation has an explicit rightmost bad endpoint of height exactly 3. They need not be necessary for the actual next prime to reset.

Write p for the last prime of the fixed prefix and apply the even drivers c_1,…,c_n, then the driver 1, to the nonnegative even input q−p. Write s_i for the sum of the drivers strictly after c_i (including that final 1), and S=p+sum_i c_i+1. For every odd q>S+1 the output is q−S. The issue is the nominal reset interval p≤q≤S+1.

- **Full reset iff** every c_i≤s_i+1.
- If there is a deficient driver, let j be the **rightmost** index with c_j>s_j+1. The largest odd q in the nominal reset interval with output not 1 is exactly **S−2s_j−3**, and its output is **3**. The top interval immediately to its right contains exactly s_j+2 odd endpoints, all with output 1.
- The largest output anywhere in the nominal reset interval is **max(1,max_i(c_i−s_i))**. The maximizing driver need not be the rightmost deficient driver.

For example the skipped-prime prefix (2,3,5,7,11,19,29) has edge (29,10,2,2,0,0,1), S=44, and rightmost deficient driver 10 with s=5. The last hole is therefore q=31 and has height 3; the maximum in the interval is 5. This is not a failure of the actual consecutive-prime wall.

## An exact first-exit proof

At each step keep the even budget U equal to one plus the sum of the remaining drivers (so U=2 immediately before the final 1). Starting q≤S+1 means the even input x lies in [0,U]. After folding through c the next budget is U−c. If x>U, then all subsequent folds are plain subtraction and the excess x−U stays fixed. If x≤U and the fold exits, it can only do so on the reflected side: x<c and c−x>U−c, equivalently x<c−(U−c). That can happen exactly at a deficient driver.

In terms of slack U−x, each step subtracts exactly 2 max(0,c−x) from the slack. Once the slack is negative no later reflection changes it. This tags the first capacity exit rather than merely comparing two later terminal states.

If the first exit is at c_i, its entering x must be even and at most c_i−s_i−3. The initial q cannot exceed p+sum of the preceding drivers+x: every forward fold satisfies x_before≤c+x_after. Hence q≤S−2s_i−3. Equality is attained by plain subtractions at each preceding step and leaves x=c_i−s_i−3 at this fold. The reflected value is then s_i+3, producing height 3. The bound is largest at the rightmost deficient driver (its suffix sum is the smallest). Similarly, the highest height from this first exit is c_i−s_i and is attained by entering at x=0 using the same plain-subtraction prefix. Those prescribed earlier inputs never exceed their budgets. These conclusions hold even when earlier backward preimages have holes.

```js
function check(c){
 const S=c.reduce((a,b)=>a+b,0),U=S+1;
 let s=1, last=null,max=1;
 for(let i=c.length-2;i>=0;i--){const d=c[i]-s;
  if(d>1&&last===null)last=S-2*s-3;
  max=Math.max(max,d);s+=c[i];
 }
 let B=null,H=1;
 for(let g=0;g<=U;g+=2){let h=g;for(const a of c)h=Math.abs(h-a);
   if(h>1)B=g;H=Math.max(H,h);
 }
 if(last!==B||max!==H)throw Error([c,S,last,B,max,H]);
 if(B!==null){let q=B;for(const a of c)q=Math.abs(q-a);if(q!==3)throw Error('last height');}
}
for(let n=0;n<=6;n++){
 let M=6**n;
 for(let w=0;w<M;w++){let a=w,c=[];for(let i=0;i<n;i++){c.push(2*(a%6));a=Math.floor(a/6);}check([...c,1]);}
}
```

The test checks all 55,987 driver lists with up to six even drivers in {0,2,4,6,8,10}, then the terminal 1, using fresh exact forwards evaluation of each even input up to the cap. None of this establishes absence of deficient drivers at all prime prefixes, or the next-prime cap at all heights.
