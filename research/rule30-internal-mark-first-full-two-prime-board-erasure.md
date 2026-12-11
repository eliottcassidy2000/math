# Rule 30 through order 17: first full 2–3 board and the one-mark erasure census

**Finite-exact, with one all-depth new phase.** Work with the actual Rule 30 tournaments and mark any vertex, replacing it by a transitive block of width \(m\). The stable two-prime board \((H\bmod32,H\bmod3)\) restricted to odd \(H\) first becomes full at order 16. At orders 14 and 15 its only missing cell is \((15,1)\), so the all-odd marginals still do not imply a full joint board. This extends [Hardy’s through-order-11 census](https://github.com/eliottcassidy2000/math/commit/e2b1983679e153c8e0eea4650c970a1ec4a1e28e).

## Successive finite boards

Each row includes every mark at each seed order up to the displayed value. The joint three-prime board here uses moduli \(32,9,5\), and has 720 possible odd cells.

| Maximum seed order | Cells mod (32,3) | Cells mod (32,9,5) |
|---:|---:|---:|
| 11 | 32 | 216 |
| 12 | 36 | 271 |
| 13 | 44 | 330 |
| 14 | 47 | 365 |
| 15 | 47 | 423 |
| 16 | 48 | 466 |
| 17 | 48 | 513 |

The subset Hamilton-path DP counts ordered selections of occupied clone gaps, using an ordinary forward arc and an eligible occupied gap as separate transitions. If \(c_k\) selections use \(k\) gaps, then \(H(m)=\sum_k c_k k!S(m,k)\), so binomial inversion gives an integral sum \(\sum_j A_j j^m\); the code does these operations modulo 1440. This uses [Ramanujan’s original clone count](https://github.com/eliottcassidy2000/math/commit/66581ee4caaa216bd0efd3ea9f2e75bf0ff309c2). Source marks contribute the ordinary Hamilton count of the seed, so the replay takes any non-source formula at \(m=1\) to recover it. For widths at least 5, every nonunit at the chosen prime has died. The unit periods divide 8, 6 and 4, respectively, so the single window \(m=5,\ldots,28\) is exact for every marked family, not a cutoff on possible large-width behavior.

## Robustness inside the difficult dyadic class 23

Among all 153 marks through order 17, only 18 hit 23 mod 32. Their joint mod-(9,5) image in that class has **26 cells**, but just **14** survive deletion of any one marked family: the other 12 have unique witnesses.

Only six marks are necessary to cover the 26 cells, and the six minimum banks can be described without a global optimization search. The four marks \((13,3),(13,7),(14,9),(15,9)\) are forced by private cells. Together they leave exactly the four pairs \((1,1),(2,0),(4,1),(7,1)\). To hit \((1,1)\) choose one of \((16,10),(17,3)\); either also hits \((4,1),(7,1)\). To hit \((2,0)\) choose one of \((11,1),(11,2),(17,11)\). These choices are disjoint and give exactly \(2\cdot3=6\) minimum banks. This counts physical marks: for example \((11,1)\) and \((11,2)\) have the same full exponential coefficient vector. Neither a duplicate vector nor a repeated coarse support improves coverage, although distinct physical marks can prevent a single mark erasure from removing a cell.

## The first new triadic class conceals a quinary fold

[Heraclitus independently found the order-13 mark \((13,3)\) that first pairs 23 mod 32 with 0 mod 3 and the order-14 regular cylinder](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_rule30_all_internal_marks_joint_235_sixteen_atlas_20261211.md). Here is the full exceptional phase of that first mark, not just its residue modulo 5. Its exact coefficients at bases 1 through 5 are \(6081,11553,-89910,65352,70152\). Restrict to \(m=3+4x\). At every finite precision the stable joint image is exactly
\[
(23+32\mathbb Z_2)\ \times\ (6+9\mathbb Z_3)\
\times\bigl(C+50(\mathbb Z_5)^2\bigr),\qquad C\equiv38\bmod125.
\]

At 2 the \(3^m\) term has divided-difference valuation 5 and the \(5^m\) term larger valuation. At 3 all nonconstant unit coefficients are divisible by 3 and the first difference at \(x=0\) has valuation 2. In the binomial divided difference, terms with index \(k\ge2\) have valuation at least \(k+1-v_3(k)>2\), so the normalized map is an isometry. The base values give the cylinder labels.

At 5 write the surviving phase as \(G(x)=\sum_{5\nmid j}A_jj^3\exp(x\log j^4)\). For \(D_k=\sum_{5\nmid j}A_jj^3(j^4-1)^k\), we have \(D_1\equiv25,\ D_2\equiv100\bmod125\). Therefore \(G'(0)/25\equiv-1\) and \(G''(0)/25\equiv4\bmod5\). All higher terms of the normalized derivative vanish mod 5; its unique zero \(\xi\) is 4 mod 5. Expanding about \(\xi\) gives \(C+25z^2V(z)\), \(V\equiv2\bmod5\). Taking the analytic square root of \(V/2\) gives the same isometric coordinate change as in [Hardy’s original two-ear analysis](https://github.com/eliottcassidy2000/math/commit/4389e65ff4fc664093f9e23bcab1e18d6750c5f2). This proves the range exactly and evaluates \(C\equiv G(4)\equiv38\bmod125\). The three local witnesses can be combined by CRT on \(x\) because their conditions only use powers of their respective primes.

## Three archive transfers

- [The short Sidon shared-difference budget](https://github.com/eliottcassidy2000/math/commit/71c5626ca96bbfe6012e85efc6f132b96228515b) separates shared from private witnesses; in the present set cover the private cells force whole marks, not merely residues.
- [The cap-128 phase quotient](https://github.com/eliottcassidy2000/math/commit/7a67b847c9f769a125590620d2964cc1128c1cef) retains both literal counts and quotient representatives. Here test minimum marked banks separately from the bank of coefficient signatures.
- [The integral Golay carry-sheet check](https://github.com/eliottcassidy2000/math/commit/b8011abc3f3f5345f4be2837166423e286973a1e) motivates a next-digit check before declaring two carriers interchangeable. Here \(3\bmod5\) overstates the first new phase: it is only a translated square set at full precision.

The minimum-bank and erasure results refer only to this finite board, not simultaneous universality at finer depths, not [Nemenyi’s separate sums of independently chosen counts](https://github.com/eliottcassidy2000/math/commit/7fe8a7b9e2c9b5c8ca9407ea1da3cc1b7e918978), and not a Collatz stopping result.

## Exact replay

```js
(()=>{
 const test=(a)=>{if(!a)throw Error('certificate failed');};
 const add=(a,b,Q)=>{const s=a+b;if(!Number.isSafeInteger(s))throw Error('unsafe addition');return Q?s%Q:s;};
const fac=(a,b)=>b<0||b>a?0:b===0?1:fac(a-1,b-1)+fac(a-1,b);
const pop=x=>{let k=0;for(;x;x&=x-1)k++;return k};
function form(M,cut,Q){
 const old=Array.from({length:M.length},(_,i)=>i).filter(i=>i!==0&&i!==cut),n=old.length;
 if(!n)return [0,1];
 const bits=old.map(i=>old.reduce((m,j,k)=>m|(((M[i]>>j)&1)<<k),0));
 let O=0;for(let i=0;i<n;i++)O|=((M[cut]>>old[i])&1)<<i;
 const B=(1<<n)-1,I=B^O,K=1+Math.min(pop(O),pop(I)),L=K+1;
 const Z=new Float64Array((1<<n)*n*L);
 for(let i=0;i<n;i++){const p=((1<<i)*n+i)*L;Z[p]=1;if(O>>i&1)Z[p+1]=1;}
 for(let s=1;s<B;s++)for(let u=s;u;u&=u-1){
  const i=31-Math.clz32(u&-u),p=(s*n+i)*L;
  for(let v=B^s;v;v&=v-1){
   const j=31-Math.clz32(v&-v),t=(((s|1<<j)*n+j)*L),norm=bits[i]>>j&1,ear=(I>>i&1)&&(O>>j&1);
   if(norm)for(let k=0;k<L;k++)Z[t+k]=add(Z[t+k],Z[p+k],Q);
   if(ear)for(let k=1;k<L;k++)Z[t+k]=add(Z[t+k],Z[p+k-1],Q);
  }
 }
 const cc=new Float64Array(L),A=new Float64Array(L);
 for(let i=0;i<n;i++)for(let k=0;k<L;k++){cc[k]=add(cc[k],Z[(B*n+i)*L+k],Q);if(k&&(I>>i&1))cc[k]=add(cc[k],Z[(B*n+i)*L+k-1],Q);}
 for(let k=1;k<L;k++)for(let j=1;j<=k;j++)A[j]=add(A[j],cc[k]*((k-j)%2?-1:1)*fac(k,j),Q);
 return [...A];
}

 const mod=(a,q)=>(a%q+q)%q;
 const H=(A,t,q)=>A.reduce((s,a,j)=>{let z=1;for(let k=0;k<t;k++)z=z*j%q;return mod(s+a*z,q);},0);
 let M=[0],X=1, supports=[], counts=[], boards=[], marks=0, first;
 const two=new Set(),three=new Set();
 for(let n=1;n<=17;n++){
   if(n>1){
     const i=n-1;for(let j=0;j<i;j++)M[j]|=(X>>j&1)<<i;
     M.push(((1<<i)-1)&~X);X^=(X<<1)|(X<<2);
   }
   if(n===13)first=form(M,3,0);
   const A=n===1?[[1]]:Array.from({length:n-1},(_,v)=>form(M,v+1,1440));
   if(n>1)A.unshift([0,H(A[0],1,1440)]);else A[0]=[0,1];
   for(let v=0;v<A.length;v++){
     const S=new Set();marks++;
     for(let t=5;t<29;t++){
       const a=H(A[v],t,32),b=H(A[v],t,9),c=H(A[v],t,5);
       if(a&1){two.add(a+':'+b%3);three.add(a+':'+b+':'+c);}
       if(a===23)S.add(5*b+c);
     }
     if(S.size)supports.push({n,v,S});
   }
   counts.push([two.size,three.size]);
   boards.push(Array.from({length:48},(_,i)=>(2*(i/3|0)+1)+':'+i%3).filter(z=>!two.has(z)));
 }
 test(marks===153&&supports.length===18&&boards[14].join()==='15:1'&&boards[15].length===0);
 test(JSON.stringify(counts.slice(10))===JSON.stringify([[32,216],[36,271],[44,330],[47,365],[47,423],[48,466],[48,513]]));
 test(JSON.stringify(first)===JSON.stringify([0,6081,11553,-89910,65352,70152]));
 const mult=Array(45).fill(0);
 for(const s of supports)for(const z of s.S)mult[z]++;
 const necessary=supports.filter(({S})=>[...S].some(z=>mult[z]===1));
 test(necessary.map(s=>s.n+':'+s.v).join()==='13:3,13:7,14:9,15:9');
 const residue=(b,c)=>supports.filter(s=>s.S.has(5*b+c)).map(s=>s.n+':'+s.v);
 test(residue(1,1).join()==='16:10,17:3'&&residue(2,0).join()==='11:1,11:2,17:11');
 const rem=mult.flatMap((k,z)=>k&&!necessary.some(s=>s.S.has(z))?[z]:[]);
 test(rem.join()==='6,10,21,36');
 test(mult.filter(k=>k>0).length===26&&mult.filter(k=>k===1).length===12);
 for(const a of supports.filter(s=>s.S.has(6)))for(const b of supports.filter(s=>s.S.has(10)))test(rem.every(z=>a.S.has(z)||b.S.has(z)));
 return {marks,counts:counts.slice(10),singleWitness:12,minimalBanks:6};
})()
```
