# One transfer bounds the sparse parity kernel at every activation surplus

**Proved, 2026-12-12.** In the complete-layer parity model, partition n ports into r positive layer widths w, and count subsets of size k=r+2j meeting every layer in an odd number. This extends the [first-surplus calculation](https://github.com/eliottcassidy2000/math/commit/abbca1b64fea65bf7bbc0fd57ffd4427041f9f8d).

* For **r+2j ≤ n < 2r**, there is an exact finite library for each j, independent of r. In any optimum, the sum of the excesses w−2 of all layers of width w≥3 is at most **4j**. The profiles and the maximum, after division by 2^(n−r), depend only on j and n−r. They stabilize by n−r=8j.
* In **2r ≤ n ≤ 3r**, exact balance is uniquely optimal whenever n−2r > **18j²+22j**. For fixed j the entire preceding transition in this range reduces to a finite library independent of r once r≥18j²+30j+1. This is a sufficient uniform bound, not a claimed exact threshold for arbitrary j.

## The common inequality

Assume j≥1 and feasibility; the positive optimum then gives a nonempty probability space of accepted active sets. Write B_u(w)=C(w,2u+1)/w and let E_a be the expected number of extra activation *pairs* in a specified layer of width a, for a uniformly sampled accepted set. Each accepted set spends exactly j extra pairs, so these expectations sum to j.

Move one port from a layer of width a to another of width b, with a≥b+2. The multiplicative width factor changes by (a−1)(b+1)/(ab). The normalized coefficients in the recipient increase. In the donor, for every term with a nonzero original weight, the normalized coefficient changes by the ratio (a−2u−1)/(a−1), including ratio zero when all a ports were active. Thus the new count divided by the old count is at least

    (b+1)(a−1−2E_a)/(ab).

Failure of the move to improve an optimum implies

    E_a ≥ (a−b−1)/(2(b+1)).                          (1)

The recipient's gain was discarded, but the actual distribution of extra pairs in the donor was retained. This is valid for *each* eligible donor against a common minimum layer.

## Below twice the layer count

A singleton exists. Sum (1) with b=1 to get sum(w−2)≤4j over wide layers. For a candidate wide multiset W let t=sum(w−2), l=|W| and v=n−r. Then the number of twos is v−t−l and the number of ones is r−v+t. So exactly the candidates t≤4j and t+l≤v need to be tried. Their exact common-normalized values are

    2^(−t−l) [z^j] product_(w in W) ( sum_(u≥0) C(w,2u+1) z^u ).

Every candidate fits for v≥8j. This classification works for all feasible r, not just asymptotically. At the first surplus the optimal wide multiset is (3) for v=2, (4) for v=3, (5) for v=4, and either (5) or (6) for v≥5. Exact replay gives the plateau entrance v=4j+1 and only the two wide multisets (4j+1) and (4j+2) for each j=1,...,5. The equality between these two candidates holds for every j by the adjacent binomial ratio; universal optimality of those two is not claimed.

## Transition above twice the layer count

Put s=n−2r. If an optimum has a singleton, then t=sum(w−2) over w≥3 still satisfies t≤4j, and the singleton count is t−s≥1. Otherwise, an unbalanced optimum at n≤3r must have a 2 and a donor of width a≥4. Sum (1) with b=2 to get T=sum(w−3) over widths w≥4 at most 6j. Hence a≤6j+3. Let l count these widths and d count the threes. Then s=d+T+l≤d+12j.

If d≥j, redistribute one of the pairs carried by the specified donor a to an unused triple layer. In a term with u≥1 pairs at the donor there are at least d−j+1 possible targets. Its normalized weight times u is at most 3B_1(a) times the normalized weight of each resulting term: indeed u B_u(a)/B_(u−1)(a)≤B_1(a), and B_1(3)=1/3. Each resulting term has at most j inverse choices of the target. Summing the weights gives

    E_a (d−j+1) ≤ 3j B_1(a).

By (1), E_a≥(a−3)/6, so d ≤ j−1+18j B_1(a)/(a−3) ≤18j²+10j, using 4≤a≤6j+3 and B_1(a)=(a−1)(a−2)/6. If d<j the same final upper bound is immediate. Thus any unbalanced optimum requires s≤18j²+22j.

For the exact finite transition, enumerate singleton profiles t≤4j, t−s≥1 as before; for singleton-free profiles enumerate widths at least 4 with T≤6j, pad with d=s−T−l threes and otherwise twos. Include the balanced profile. For r large as stated all these candidates with nonnegative padding are feasible. Their common multiplier 2^r cancels, so one finite table is conclusive for every such r over this range. The replay gives last nonbalanced-optimum offsets s=8,14,19,24 for j=1,2,3,4 respectively (including ties with balance if present). For j=1 the threshold agrees with Ramanujan's sharper result with respect to r.

## Exact replay

The script checks the lower kernel against 200 problems by enumerating all layer partitions, and scores 2,935,289 candidate profiles in the upper finite libraries. All counts are exact. The formal model uses parity of active subsets, not independence or a prime-density prediction.

```js
function C(n,k){if(k<0||k>n)return 0n;let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;}
function parts(max,visit){function go(s,L){visit(L,s);for(let x=L.at(-1)||1;x+s<=max;x++)go(s+x,L.concat(x));}go(0,[]);}
function score(j,wide,twos){let D=[1n,...Array(j).fill(0n)];for(const w of wide){let X=Array(j+1).fill(0n);for(let u=0;u<=j;u++)for(let v=0;v+u<=j;v++)X[u+v]+=D[u]*C(w,2*v+1);D=X;}return D[j]<<BigInt(twos);}
function low(j){const all=[];parts(4*j,(L,t)=>{let z=t+L.length;all.push([z,score(j,L.map(x=>x+2),8*j-z),L.map(x=>x+2)]);});return Array.from({length:6*j+1},(_,v)=>{v+=2*j;const fits=all.filter(x=>x[0]<=v),hi=fits.reduce((a,x)=>a>x[1]?a:x[1],0n);return [v,fits.filter(x=>x[1]===hi).map(x=>x[2]),String(hi)];});}
function full(n,r,j){let best=-1n,W=[];function go(left,z,min,A){if(left===0){if(z)return; const v=score(j,A,0);if(v>best){best=v;W=[]}if(v===best)W.push(A.filter(w=>w>2).join(","));return;}for(let x=min;x*left<=z;x++)go(left-1,z-x,x,A.concat(x));}go(r,n,1,[]);return [best,[...new Set(W)].sort().join(";")];}
function check(){let cnt=0;const plateaux=[];for(let j=1;j<=5;j++){const out=low(j);let st=out.length-1;while(st&&String(out[st-1].slice(1))===String(out[st].slice(1)))st--;plateaux.push([j,out[st],out[0].slice(0,2)]);for(let r=2*j+1;r<=14;r++)for(let n=r+2*j;n<2*r;n++){const v=n-r,p=out[Math.min(v-2*j,out.length-1)];const reduced=BigInt(p[2])>>BigInt(Math.max(0,8*j-v));const scaled=v>8*j?reduced<<BigInt(v-8*j):reduced;const [best,w]=full(n,r,j);if(best!==scaled||w!==p[1].map(x=>x.join(",")).sort().join(";"))throw Error([n,r,j,best,scaled,w,p]);cnt++;}}return {cnt,plateaux,first:low(1)};}

function coeff(j,L){return Array.from({length:j+1},(_,i)=>score(i,L,0));}
function high(j){const S=18*j*j+22*j, out=[];const pool=[];
 parts(6*j,(L,t)=>{const wide=L.map(x=>x+3),cost=t+L.length;pool.push([wide,cost,coeff(j,wide)]);});
 const lowPool=[];parts(4*j,(L,t)=>{lowPool.push([t,L.map(x=>x+2),score(j,L.map(x=>x+2),8*j-t-L.length)]);});
 let last=null,winner=null, rows=0;
 for(let s=0;s<=S;s++){
    const scale=BigInt(S+8*j+1), powers=[1n];for(let i=1;i<=s;i++)powers.push(3n*powers[i-1]);
    const baseline=s>=j ? C(s,j)*powers[s-j] << (scale-BigInt(s)) : 0n;
    let best=baseline,out=[["balanced",s]];
    for(const [wide,cost,D] of pool){if(!wide.length||cost>s)continue;const th=s-cost;
     let a=0n;for(let i=0;i<=j&&i<=th;i++)a+=D[j-i]*C(th,i)*powers[th-i];
     a<<=scale-BigInt(th+wide.length);
     if(a>best){best=a;out=[];}if(a===best)out.push([wide,th,0]);rows++;
    }
    for(const [t,wide,sc] of lowPool){if(t<=s)continue;const a=sc<<(scale+BigInt(s-8*j));if(a>best){best=a;out=[];}if(a===best)out.push([wide,0,t-s]);rows++;}
    if(out.length!==1||out[0][0]!=="balanced"){last=s;winner=out;}
 }
 return {j,last,winner,rows};
}

console.log(check());
console.log(Array.from({length:4},(_,i)=>high(i+1)));
```
