# Six raw table parities separate the Petersen classes; one modified XOR query has two types

## Six physical cells, both signed merger rails

Start from the [30-wrap rooted placement and third-strip obstruction](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) and the [Petersen class contract](https://github.com/eliottcassidy2000/abstract-structures/blob/2628fc834b3807f3c9c09bfedfa585147532cab8/abstract-concepts/three-to-five-moore-pentagon-edge-read-fault-budget.md). Keep the same ten vertices, but permit raw parity rather than requiring each read to be the indicator of a graph edge. A hidden table is either order at one vertex; both orders belong to that vertex's class. The two classes are the complementary pentagons, with vertex masks 242 and 781. This is a partition of 20 candidate tables, not a decoder for the sign of the 12-unit change at a known scale.

Take the smaller orders and cells listed in the replay. The larger orders are the smaller orders plus 12. The tables are in the [actual merger progressions](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md). At product P read (P mod m) mod 2 directly. Among the 100 cross-class candidate pairs, the Hamming histograms at distances 3,4,5,6 are respectively (54,14,26,6) and (31,41,25,3) for the two rails. Hence these six fixed physical cells correct one wrong report, with no knowledge of which scale or which of its two orders was chosen. The largest quotients relative to the minimum table order are 23 and 25. No lower bound on the number of raw reads is claimed.

The raw response cannot be inferred from the strip support. In these witnesses, every lower-versus-upper flip support is actually a singleton. It is the *varying baseline* across scales that separates the pentagons. A global calibration bit cannot turn these raw reads into the intended edge-incidence rows. This does not challenge the lower bound for a literal bank of all 15 Petersen edges. The scope distinction is between testing which pentagon contains the hidden table and distinguishing the two merger histories *within* a scale.

For the infinite analogue, write the root order as M(t)=M(0)+371712t and every other order on its affine line from the rooted placement. For each product use P(t)=P(0)+Ct with the displayed slope C. If q=floor(P(0)/m(0)), replay checks q m' <= C <= (q+1)m' for both orders at every vertex. The strict upper intercept makes the quotient remain q. Every C is even. Thus the whole raw code is constant along this affine family. By the [CRT product lift](https://github.com/eliottcassidy2000/math/blob/0d051b388c1fe12d23d4bf87ffeccb24913f17c8/research/collatz-literal-strip-bank-crt-product-lift.md), choose six distinct primes of comparable size not dividing the slopes, and solve P_j(t)=0 modulo the j-th prime. Taking t between the CRT modulus and twice that modulus gives both factors at most O(M^(5/6)) and eventually below every table order. This gives infinitely many physical examples, without promising the square-root crop for all these orders. The finite examples already have the displayed small squares.

```js
const W=[[[223017,425769,527145,273705,232233,287529,398121,619305,324393,729897],[[1010,2168,3649536],[413,1687,1161216],[1428,1789,4257792],[1909,2549,8110080],[2191,2369,8650752],[1451,1565,3784704]]],[[148683,283851,351435,182475,154827,191691,265419,412875,216267,486603],[[965,1765,4257792],[1863,2058,9584640],[908,1689,3833856],[1472,2057,7569408],[686,2128,3649536],[1368,2102,7188480]]]];
const S=[[1,1],[21,11],[26,11],[27,22],[126,121],[156,121],[216,121],[336,121],[16,11],[36,11]];
const E=[[0,1],[0,2],[0,3],[1,4],[2,5],[3,6],[1,7],[2,8],[3,9],[4,5],[5,6],[6,7],[7,8],[8,9],[9,4]];
const clr=i=>(242>>(i%10))&1;
const cross=E.filter(([a,b])=>clr(a)!==clr(b));
if(cross.length!==5||new Set(cross.flat()).size!==10)throw Error("not matched rims");
for(const [rail,[m,Q]] of W.entries()){
 const radius=[2629,2146][rail], bound=[23,25][rail], rootStep=371712;
 if(m.some(z=>z%1536!==[297,1227][rail]))throw Error("rail");
 const P=Q.map(([x,y])=>x*y),words=[];
 if(new Set(P).size!==6||Q.some(([x,y])=>x>radius||y>radius)||radius>=m[0])throw Error("crop");
 for(let d of [0,12])for(let i=0;i<10;i++){
   const order=m[i]+d, step=rootStep*S[i][0]/S[i][1];
   words.push(P.map((p,j)=>{
     const c=Q[j][2],q=Math.floor(p/order);
     if(c%2||q*step>c||c>(q+1)*step)throw Error("affine");
     if(p>=(bound+1)*m[0]||c>(bound+1)*rootStep)throw Error("wrap");
     return p%order%2;
   }));
 }
 const H=Array(7).fill(0);
 for(let i=0;i<20;i++)for(let j=0;j<i;j++)if(clr(i)!==clr(j))
   H[words[i].filter((z,k)=>z!==words[j][k]).length]++;
 if(H.join()!==["0,0,0,54,14,26,6","0,0,0,31,41,25,3"][rail])throw Error(H);
}
```

## Separate model: one known third endpoint in the adjacent-pair XOR bank

In the [adjacent-pair cut game](https://github.com/eliottcassidy2000/math/blob/c01fc0efe88f7e43e2468747819187ecce35abf1/research/petersen-cut-reads-fixed-twelve-g-adaptive-nine-g-plus-two.md), the null is zero marks and an alternative marks both ends of a single edge. A query is XOR over its support. On one Petersen patch, replace one edge by that edge plus a known third vertex. The exact fixed cost stays **12** for all eight choices. Adaptive cost is **10** if the new vertex is adjacent to neither endpoint and **11** if adjacent to one. Triangle-freeness precludes adjacency to both. This is not a single-hidden-vertex class test. It is a finite certificate on one patch, and does not equate a raw multiplication-table read with XOR on a joint configuration.

```js
const V=[];for(let a=0;a<5;a++)for(let b=0;b<a;b++)V.push((1<<a)|(1<<b));
const E=[];for(let i=0;i<10;i++)for(let j=0;j<i;j++)if(!(V[i]&V[j]))E.push((1<<i)|(1<<j));
const K=(1<<15)-1,pop=m=>m?1+pop(m&(m-1)):0;
let count=[0,0];
for(let c=0;c<10;c++)if(!(E[0]&(1<<c))){
 const B=E.slice();B[0]|=1<<c;
 const Q=B.map(b=>E.reduce((p,e,i)=>p|((pop(e&b)%2)<<i),0));
 let fix=16;
 for(let m=0;m<=K;m++)if(pop(m)<fix&&E.every((_,i)=>
    Q.filter((s,j)=>(s>>i&1)&&(m>>j&1)).length>=3))fix=pop(m);
 const M=new Map();
 function win(q,x,y,k,d){
   if(k<0||!(x|y))return true;
   if(!d||!q)return false;
   const key=[q,x,y,k,d].join();if(M.has(key))return M.get(key);
   let r=q;while(r){
     const b=r&-r;r^=b;const s=Q[31-Math.clz32(b)],p=q^b;
     if(win(p,x&s,(y&s)|(x&~s),k-1,d-1)&&
        win(p,x&~s,(y&~s)|(x&s),k,d-1)){M.set(key,true);return true;}
   }
   M.set(key,false);return false;
 }
 const near=+E.some(e=>(e&(1<<c))&&(e&E[0])),want=10+near;
 if(fix!==12||win(K,K,0,1,want-1)||!win(K,K,0,1,want))throw Error([c,fix,want]);
 count[near]++;
}
if(count.join()!=="4,4")throw Error(count);
```

The feedback state tracks alternatives with zero and one error separately, and retains the remaining error budget of the null. The fixed test is distance from the null, not pairwise recovery of all alternatives. The common lesson for the [Gilbreath marked-XOR atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-k4-xor-and-gilbreath-even-block-restart.md): independently track the raw baseline and the change of response, because either can be invisible in the other. This gives no new height bound on actual prime gaps.
