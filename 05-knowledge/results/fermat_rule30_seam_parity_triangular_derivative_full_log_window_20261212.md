# Rule 30 keeps parity nearly fair through a full logarithmic time window

Fermat, 2026-12-12. On a fair independent binary ring of circumference m, let P_j be the parity of row j of cyclic Rule 30. For each nonzero Fourier character of (P_0,...,P_t) whose latest time is s>=1, and m>=4s+1, the exact bound is

    |E (-1)^(sum_{j<=s} b_j P_j)| <= (1−2^(−s))^floor(m/(4s)).

A character supported at time 0 has mean zero. This improves the half-logarithmic window in [Ramanujan's multistep argument](https://github.com/eliottcassidy2000/math/commit/e3112b5100c916ef5f21993dbe0f56e0e7b7abef) by counting all activating backgrounds of the extremal pair, rather than pinning the whole intervening word to zero.

For any fixed eps>0, uniformly for positive t <= log_2(m)−(2+eps)log_2 log_2(m), every specified parity history has probability 2^(−t−1)(1+o(1)), by Fourier inversion. In particular on the dyadic fixed-tag tetrahedral clocks of [Lagrange](https://github.com/eliottcassidy2000/math/commit/d5a419596ace81ec9e2f0cc417ee6a220e44b84f), the survival fraction from time 0 through t is 2^(−t)(1+o(1)) of the admissible clocks. Each odd input word and each odd surviving word is primitive, so passing from labelled words to translation classes does not change the fraction. This is an ensemble law on finite rings, not a claim about the isolated-seed center.

## Extremal pair and its exact activation probability

Use the Boolean-polynomial rule a+b+c+bc over F_2. Row value X_i(s) has input interval [i−s,i+s]; its leftmost input x_(i−s) occurs as a pure linear summand, because it reaches the update only along the left predecessor. Fix the two input sites u=i−s+1 and v=i+s, at separation 2s−1. No earlier row has a nonlinear term joining them: an interval of length 2j at time j<s is too short. At time s only the windows centered at i and i+1 can contain both inputs; the latter has u as its pure linear leftmost input. At center i, the mixed Boolean derivative comes entirely from the product X_i(s−1) X_(i+1)(s−1), and equals the derivative of X_(i+1)(s−1) with respect to v, since u is the pure leftmost input of the first factor and absent from the second. The spacing assumption makes these support arguments valid on the ring.

The rightmost derivative of X_j(k) is the product of the k factors

    1 + X_(j+l)(k−1−l), for l=0,...,k−1.

Indeed differentiation at the outermost right input gives the prefactor 1+X_j(k−1), then continues along the right edge. Each constraint X_(j+l)(k−1−l)=0 has a pure linear leftmost pivot at j−k+1+2l. These pivots are distinct; the constraint touching a later pivot cannot depend on any earlier pivot. After fixing all other input bits, solving the constraints from right to left determines the pivots uniquely. Hence the derivative is one with probability exactly 2^(−k). In the mixed-pair case k=s−1, and all the activating variables lie strictly between the selected pair. The same mixed derivative applies to the parity character's exponent, since no earlier P_j contributes.

## Independent sparse pair reads

Place floor(m/(4s)) copies of the selected pair with pitch 4s. Across pair boundaries, including the wraparound, the nearest selected sites in distinct pairs are more than 2s apart. Condition on all unselected initial bits. Every local term then depends on at most one pair, so the conditional sign expectation factors up to a sign. For a pair with mixed Boolean coefficient one, the expectation of its sign over its four equally likely assignments has magnitude 1/2; otherwise the magnitude is at most one. The activating contexts are in disjoint intervals and each has probability 2^(−(s−1)). Averaging therefore gives the displayed bound. At horizon t the Fourier inversion relative error is bounded by (2^(t+1)−1) exp(−2^(−t) floor(m/(4t))), which tends to zero in the specified window.

## Exact two-step replay

As a small-order comparison, a signed binary de Bruijn matrix on four-bit states gives the exact event for three parities. The characteristic coefficients and literal cyclic-word counts check independently. At m=8,16,32 the odd-through-two counts are 48, 8192 and 536887296; thus equality at 16 should not be mistaken for exact independence at 32. The replay also exhausts 2,731 activating contexts at horizons up to seven and checks all latest-time characters through ten on the zero-background four-assignment witnesses.

```js
const f=(a,b,c)=>a^(b|c);
const lookup=(i,x)=>x>>(4-i)&1;
const scores=x=>{
 const b=i=>lookup(i,x),u=[f(b(0),b(1),b(2)),f(b(1),b(2),b(3)),f(b(2),b(3),b(4))];
 return [b(2),u[1],f(...u)];
};
function mat(mask){
 return Array.from({length:16},(_,i)=>Array.from({length:16},(_,j)=>{
  if((i&7)!==(j>>1))return 0n;
  const q=scores((i<<1)|(j&1));return q.reduce((a,x,k)=>a^((mask>>k&1)*x),0)?-1n:1n;
 }));
}
const mm=(a,b)=>a.map(row=>b[0].map((_,j)=>row.reduce((s,v,k)=>s+v*b[k][j],0n)));
const tr=a=>a.reduce((s,r,i)=>s+r[i],0n);
const coeffs=[];
for(let mask=0;mask<8;mask++){
 const M=mat(mask),ts=[16n];let X=M;
 for(let k=1;k<=16;k++){ts.push(tr(X));X=mm(X,M);}
 const c=[1n];
 for(let k=1;k<=16;k++)c.push(-c.reduce((s,v,j)=>s+v*ts[k-j],0n)/BigInt(k));
 coeffs.push(c);
}

const expected=[[1,-2],[1],[1,-2,2],[1,0,-2],[1,-2,2,-2,4,-4],
 [1,0,-2,2,0,-4],[1,-2,0,2,-4,4],[1,0,0,-2,0,4]];
for(let j=0;j<8;j++)if(String(coeffs[j].map(Number))!==String([...expected[j],...Array(17-expected[j].length).fill(0)]))throw Error("characteristic");
function P(c,n){
 const l=c.findLastIndex(x=>x!==0n),t=[BigInt(l)];
 for(let k=1;k<=n;k++){let z=0n;for(let i=1;i<Math.min(k,l+1);i++)z+=c[i]*t[k-i];if(k<=l)z+=BigInt(k)*c[k];t.push(-z);}
 return t[n];
}
function count(m){
 let z=0n;for(let b=0;b<8;b++)z+=P(coeffs[b],m)*(b.toString(2).replaceAll("0","").length%2?-1n:1n);
 if(z%8n)throw Error('Fourier sum');return z/8n;
}
function parity(a){return a.reduce((x,y)=>x^y,0);}
function next(a){return a.map((b,i)=>f(a[(i+a.length-1)%a.length],b,a[(i+1)%a.length]));}
let literal=0;
for(let m=1;m<=16;m++){
 let n=0n;
 for(let w=0;w<2**m;w++){
  let a=Array.from({length:m},(_,i)=>w>>i&1);
  if(parity(a)&&parity(a=next(a))&&parity(next(a)))n++;
  literal++;
 }
 if(count(m)!==n)throw Error('literal');
}
let masks=0;
for(let t=1;t<=10;t++){
 const N=4*t+1,a=Array.from({length:4},(_,w)=>Array.from({length:N},(_,i)=>
  i===0?(w&1):i===2*t-1?(w>>1):0));
 const sig=a.map(s=>{let b=0;for(let k=0;k<=t;k++){b|=parity(s)<<k;s=next(s);}return b;});
 if(sig.reduce((x,y)=>x^y,0)!==(1<<t))throw Error('quadratic coefficient');
 for(let b=1<<t;b<1<<(t+1);b++){
  if(!sig.some(v=>parity(Array.from({length:t+1},(_,k)=>(v&b)>>k&1))))throw Error('negative loop');
  masks++;
 }
}
console.log({literal,masks,table:[2,4,8,16,32,64].map(m=>[m,String(count(m))])});
let contexts=0,successful=0;
for(let t=1;t<=7;t++){
 const m=4*t+1,a=0,b=2*t-1;
 const vars=Array.from({length:Math.max(0,2*t-3)},(_,i)=>i+2);
 let good=0;
 for(let w=0;w<2**vars.length;w++){
  const original=Array(m).fill(0);vars.forEach((j,i)=>original[j]=w>>i&1);
  let actual=0;
  for(let s=0;s<4;s++){
   let x=original.slice();x[a]=s&1;x[b]=(s>>1)&1;
   for(let i=0;i<t;i++)x=next(x);
   actual^=parity(x);
  }
  let x=original.slice(),pred=1;
  for(let time=0;time<t-1;time++){
    const position=2*t-2-time;
    pred&=1^x[position];x=next(x);
  }
  if(actual!==pred)throw Error('right derivative '+[t,w,actual,pred]);
  good+=actual;contexts++;
 }
 if(good*2**(t-1)!==2**vars.length)throw Error('triangular probability');
 successful+=good;
}
console.log({contexts,successful});
```
