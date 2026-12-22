# Seventh-degree arc register: small-prime sectors and exact dyadic period compression

2026-12-22. Complement [Weil's prime-to-ten degree-six bank](https://github.com/eliottcassidy2000/math/commit/13748191a725e9c8d5401ca493da91f40acb7def) and [Euclid's full degree-six census](https://github.com/eliottcassidy2000/math/blob/c17d1eff37eea1070156523e9f0b825c4c77e5cf/research/euclid-pi-degree-six-polynomial-phase-exact-arc-and-width-census-20261222.md). The following is an exact classification of p<=7 primary sectors of S_7, not yet a census of larger primes.

## Small primes in degree seven

Use [the cubic-wrap period lemma](https://github.com/eliottcassidy2000/math/commit/6c7a30c54350d6818ccec28dccba3f907baedd4e). For a prime-primary sector of period p^t, its denominator divides p^(t+floor((d-1)/(p-1))). More generally the same binomial argument gives W^k f=0 for W=U^(p^(t-1))-1 when
    (k-1)t >= k+floor((d-k)/(p-1)).
This is obtained by bounding coefficient valuations of each Delta^K term in W^k and using the earlier descending difference bound. In d=7:
- p2: t<=3, q divides 512. If t=3, W=U^4-1 has W^4 f=0. Since W^2=-2W on an 8-cycle, 8Wf=0. Write g=Wf; each centered g value is a multiple of 1/8 with norm <=6/25, so g_j is 0 or +/-64 in numerator units q512. Also g_(j+4)=-g_j. Now Delta^8 g=0 mod512. Dividing the cyclic eight-coordinate stencil by 2 gives [1,-4,14,-28,35,-28,14,-4] mod256. Applying this to the anti-periodic g reduces the row to (-34,24,0,-24) on the four values. The three latter terms vanish mod256; the first is nonzero for g_j=+/-64. Thus all g_j=0! Period 8 is impossible: the exact allowed period is at most four, and q divides 256.
- p3: t<=2, q divides 243. If t=2, W=U^3-1 and W^4 f=0. Expanding (1+W)^3=1, then multiplying by W^2 and W, gives 3W^3=3W^2=0 and 3W=-W^3, hence 9Wf=0. Thus each of the three stride-three lanes has constant residue mod27 in integer units q243. This makes the period-nine enumeration small while retaining genuine nine-period phases.
- p5,p7: t<=1; q divides p^2. The cyclic period-p relation Delta^p=-p Delta V(Delta), V a unit modulo p, implies Delta^8 f=0 iff the reduced F_p word has degree <=8-p. Equivalently use degree-three polynomials at p5 and linear polynomials at p7, then independently lift every reduced value into the centered allowed interval.

The exact primary arc counts are:

| p | denominator cap | period cap | number | least periods |
|---|---:|---:|---:|---|
| 2 | 256 | 4 | 173 | 1,2,4: 1,30,142 |
| 3 | 243 | 9 | 145 | 1,3,9: 1,120,24 |
| 5 | 25 | 5 | 483 | 1,5: 1,482 |
| 7 | 49 | 7 | 97 | 1,7: 1,96 |

For p7 the number is analytical: the zero polynomial yields one lift, and each of the six nonzero slopes visits all residue classes once. Four residues (2,3,4,5) have two allowed lifts in [-5,5], the others one; hence 1+6*2^4=97. For p5 the reduced-polynomial calculation has 125 cubic candidates, with lift multiplicity determined solely by the number of values 2 and 3.

Exact combined CRT extrema of these four prime sectors give 112,821 phases supported entirely on {2,3,5,7}. This is a lower bound for full S_7 until larger prime sectors are finished (not the coprime denominator bank). The numbers by bitmask with prime order 2,3,5,7 are
    mask 0..15: 1,172,144,6266,482,8172,8652,75864,96,1152,1380,8340,300,1200,600,0.
In particular no phase in this restricted bank uses all four prime factors. The computation groups each primary word by its exact signed extrema and convolves these two registers, discarding whenever either combined extreme exceeds 3/25. CRT realizes each combination, and their total absolute extent is <=12/25 so no circular wrap is possible.

Independent direct reduced 256-grid replay checked all 61^3 candidates for p2, and the compressed p3 replay checked 870,489 candidate words. A separate period-eight q512 replay also found exactly 173, every one actually period at most four. The following short integer census suffices for the stated counts.

```javascript
function mod(x,q){return (x%q+q)%q}
function ok(v,q){let a=v.slice();for(let i=0;i<8;i++)a=a.map((x,j)=>mod(a[(j+1)%a.length]-x,q));return a.every(x=>!x)}
let two=[];
for(let a=-30;a<=30;a++)for(let b=-30;b<=30;b++)for(let c=-30;c<=30;c++){let f=[0,a,b,c];if(ok(f,256))two.push(f)}
let lanes=Array.from({length:27},(_,r)=>Array.from({length:59},(_,i)=>i-29).filter(x=>mod(x,27)===r)),three=[];
for(let a=-29;a<=29;a++)for(let b=-29;b<=29;b++)for(let c of [-27,0,27])for(let d of [-27,0,27])
for(let e of lanes[mod(a,27)])for(let f of lanes[mod(a,27)])for(let g of lanes[mod(b,27)])for(let h of lanes[mod(b,27)]){
 let v=[0,a,b,c,e,g,d,f,h];if(ok(v,243))three.push(v);
}
function reduced(p,q,t){
 let cap=Math.floor(3*q/25),A=Array.from({length:p},(_,r)=>Array.from({length:2*cap+1},(_,i)=>i-cap).filter(x=>mod(x,p)===r)),out=[];
 for(let k=0;k<p**t;k++){
   let a=[],z=k;for(let i=0;i<t;i++){a.push(z%p);z=Math.floor(z/p)}
   let v=Array.from({length:p},(_,x)=>mod(a.reduce((s,c,j)=>s+c*x**(j+1),0),p)),w=[0];
   function dfs(){if(w.length===p){out.push(w.slice());return}for(let x of A[v[w.length]]){w.push(x);dfs();w.pop()}}
   dfs();
 }
 return out;
}
let five=reduced(5,25,3),seven=reduced(7,49,1);
console.log([two,three,five,seven].map(x=>x.length));
const groups=[two,three,five,seven],qs=[256,243,25,49],Q=qs.reduce((a,b)=>a*b,1);
let H=new Map([["0,0,0",1]]);
for(let i=0;i<4;i++){
 let P=new Map();
 for(let v of groups[i]){
  let a=-Math.min(...v)*Q/qs[i],b=Math.max(...v)*Q/qs[i],k=[a,b,(a||b)?1:0].join(",");
  P.set(k,(P.get(k)||0)+1);
 }
 let N=new Map();
 for(let [s,n] of H)for(let [t,w] of P){
  let [a,b,m]=s.split(",").map(Number),[c,d,j]=t.split(",").map(Number);
  if(25*Math.max(a+c,b+d)>3*Q)continue;
  let k=[a+c,b+d,m|(j<<i)].join(",");N.set(k,(N.get(k)||0)+n*w);
 }
 H=N;
}
let by=Array(16).fill(0);for(let [k,v] of H)by[Number(k.split(",")[2])]+=v;
console.log(by,by.reduce((a,b)=>a+b,0));
```

Archive roots: [intrinsic guard-debt period-four carrier](https://github.com/eliottcassidy2000/math/commit/656cb3033994c54e128023f1b81a831761f5c3b2) similarly tests the actual recurrent coordinate rather than the whole denominator; [ramified Farey six-four fold](https://github.com/eliottcassidy2000/math/commit/0bb64ab884a40dc672b8cd0874f7d5b81fe228b6) differentiates primary fold partners from cover edges; [ramified golden Pisano attachment](https://github.com/eliottcassidy2000/math/commit/94f5716c76a1056590bd70acd8cefc15f41654f2) shows why a coherent primary lift and an arbitrary primary word must be counted separately. Here a genuine period-nine sheet survives but the potential period-eight sheet is analytically excluded. No pi-specific approximation supply follows.
