# Two erased interior-gap marks: exactly 31 fixed sites or 13 adaptive attempts

Extends [Neményi's one-erasure interior model](nemenyi-gilbreath-interior-marks-single-erasure.md) on the same hundred finite panels. Each successful report asserts that the named mark is strictly inside the indexed prime gap, and supplies all positive odd prime factors of that mark. The displayed absolute label is not a decoder input. Two flagged erasures remove both kinds of information at their sites; no rereads. This optimizes physical attempts only, not divisor cost or largest factor.

Each of the eight isolated unresolved panels needs three fixed sites (or one successful adaptive attempt). Full receipts at each of the following sites independently certify its panel:
```
185797: 185545, 185547, 185549
361213: 360561, 360583, 360603
407401: 407187, 407189, 407199
790529: 790251, 790273, 790275
1053617: 1053327, 1053349, 1053371
1240559: 1240201, 1240211, 1240225
1302017: 1301481, 1301599, 1301717
1446761: 1446095, 1446109, 1446143
```
The isolated supports are disjoint from each other and from the two overlapping panels.

## Fixed lower bound and attaining bank

The overlap needs seven sites. Four sites cannot handle two losses because all their surviving pairs would have to certify; the three known clean pairs do not make a four-clique. Five sites cannot do so because among the 122 possible sites the only sets of four all of whose triples are clean are the two from the one-erasure result. The same conclusion for five follows from the six-site bound by monotonicity. For six sites every one of their four-subsets would have to certify. Of 39307 clean four-sets, 460 five-sets have all four-subsets clean, but no six-set does. The calculation takes full same-prime phase conflicts into account. An attaining seven-site bank is
```
435581, 435591, 435643, 435689, 435693, 435705, 435735
```
All of its 21 possible loss pairs were checked. Thus the total is 8·3+7=31.

## Feedback

The exact overlap cost is five. With only four attempts, after a first success the adversary may erase two of the next three attempted sites. On the branch where he keeps the first, any surviving second success must partner the first: two successes are all that remain after two erasures. In particular on the path that successively erases the next two, each of the three possible next sites must be a clean partner when it is kept (spend the remaining erasures immediately afterwards). The maximum degree of the clean pair graph is two.

For the upper bound, the nested tree below has at most five attempted sites. A retry list means to try those sites in order until one report survives. Each name uses all of its available positive odd factors and its strict position. It covers every erasure pattern with at most two losses.
```json
{
  "probe": 435705,
  "pass": {
    "probe": 435643,
    "pass": {
      "retry": [
        435591,
        435689,
        435693
      ]
    },
    "erase": {
      "probe": 435591,
      "pass": true,
      "erase": {
        "probe": 435689,
        "pass": {
          "probe": 435735,
          "pass": true
        }
      }
    }
  },
  "erase": {
    "probe": 435643,
    "pass": {
      "probe": 435591,
      "pass": {
        "retry": [
          435689,
          435693
        ]
      },
      "erase": {
        "probe": 435689,
        "pass": {
          "probe": 435693,
          "pass": true
        }
      }
    },
    "erase": {
      "probe": 435591,
      "pass": {
        "probe": 435689,
        "pass": {
          "probe": 435767,
          "pass": true
        }
      },
      "erase": null
    }
  }
}
```
Run the eight isolated panels first, retaining one successful singleton in each and using spares only on erasure. If j losses are spent there, the overlap needs at most 5, 3, 2 attempts for j=0,1,2 respectively (use the previously proved one-loss or clean tree when appropriate). Total cost is at most 13. Conversely the adversary can reserve both losses for the overlap, forcing five attempts there and one success in each isolated panel. Hence 13 is sharp.

## Exact replay

Take `data=unresolved` from [Hardy's admissible-tape replay](hardy-gilbreath-hundred-panels-anchor-prime-ceiling-frontier.md) before its line defining split. The site arrays and rival order match the eight isolated and two overlapping panels. For a subset of sites a rival is blocked exactly by some singleton (an impossible gap bound or a prime zero) or some pair (inconsistent phase mod a shared factor); taking the union of the pair masks also includes singleton vetoes. Test clean four-sets, then extend by a site only if every new four-subset is clean.
```js
const census=(function(data){
const H=data.filter(v=>v.p===435817||v.p===435859);
const R=H.flatMap(({C,bad})=>bad.map(z=>({C,z})));
const index=new Map();for(let a=0;a<2;a++){const C=H[a].C;for(let i=0;i+1<C.length;i++)for(let x=C[i]+2;x<C[i+1];x+=2) index.set(x,true);}
const factor=n=>{let p=[];for(let i=3;i*i<=n;i+=2)if(n%i===0){p.push(i);while(n%i===0)n/=i;}if(n>1)p.push(n);return p;};
const X=[...index.keys()].sort((a,b)=>a-b),ALL=(1n<<BigInt(R.length))-1n,bits=R.map((_,i)=>1n<<BigInt(i));
const D=X.map(x=>R.map(({C,z})=>{let i=C.findIndex((y,j)=>y<x&&x<C[j+1]);return i<0?null:[C[i]-z[i],z[i+1]-z[i]<=x-C[i]];}));
const F=X.map(factor),S=X.map((x,i)=>D[i].reduce((b,v,k)=>v&&(v[1]||F[i].some(p=>R[k].z.some(a=>(a+v[0])%p===0)))?b|bits[k]:b,0n));
const J=X.map((x,i)=>X.map((y,j)=>{let p=F[i].filter(v=>F[j].includes(v));let b=S[i]|S[j];if(i===j||!p.length)return b;for(let k=0;k<R.length;k++)if(D[i][k]&&D[j][k]&&p.some(q=>(D[i][k][0]-D[j][k][0])%q!==0))b|=bits[k];return b;}));

const N=X.length;
const choose=(n,k)=>{let a=1;for(let j=1;j<=k;j++)a=a*(n-j+1)/j;return n<k?0:a;};
const C=Array.from({length:N+1},(_,n)=>Array.from({length:5},(_,k)=>choose(n,k)));
const id=(a,b,c,d)=>a+C[b][2]+C[c][3]+C[d][4];
const good=new Uint8Array(C[N][4]);
for(let d=3;d<N;d++)for(let c=2;c<d;c++)for(let b=1;b<c;b++){let u=J[d][c]|J[d][b]|J[b][c];for(let a=0;a<b;a++)if((u|J[d][a]|J[c][a]|J[b][a])===ALL)good[id(a,b,c,d)]=1;}
let counts={},examples={};
function compatible(L,d){
 for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++)for(let k=j+1;k<L.length;k++)if(!good[id(L[i],L[j],L[k],d)])return false;
 return true;
}
let n5=0,n6=0,example=null;
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)for(let d=c+1;d<N;d++)if(good[id(a,b,c,d)]){
 let L=[a,b,c,d];for(let e=d+1;e<N;e++)if(compatible(L,e)){
 n5++;let M=[...L,e];for(let f=e+1;f<N;f++)if(compatible(M,f)){n6++;if(!example)example=[...M,f].map(i=>X[i]);}
 }
}
return {good:good.reduce((a,b)=>a+b),n5,n6,example};
})(data);
if(census.good!==39307||census.n5!==460||census.n6!==0)throw Error("fixed census");
const feedback=(function(data,LIMIT){
const H=data.filter(v=>v.p===435817||v.p===435859);
const R=H.flatMap(({C,bad})=>bad.map(z=>({C,z})));
const index=new Map();for(let a=0;a<2;a++){const C=H[a].C;for(let i=0;i+1<C.length;i++)for(let x=C[i]+2;x<C[i+1];x+=2) index.set(x,true);}
const factor=n=>{let p=[];for(let i=3;i*i<=n;i+=2)if(n%i===0){p.push(i);while(n%i===0)n/=i;}if(n>1)p.push(n);return p;};
const X=[...index.keys()].sort((a,b)=>a-b),ALL=(1n<<BigInt(R.length))-1n,bits=R.map((_,i)=>1n<<BigInt(i));
const D=X.map(x=>R.map(({C,z})=>{let i=C.findIndex((y,j)=>y<x&&x<C[j+1]);return i<0?null:[C[i]-z[i],z[i+1]-z[i]<=x-C[i]];}));
const F=X.map(factor),S=X.map((x,i)=>D[i].reduce((b,v,k)=>v&&(v[1]||F[i].some(p=>R[k].z.some(a=>(a+v[0])%p===0)))?b|bits[k]:b,0n));
const J=X.map((x,i)=>X.map((y,j)=>{let p=F[i].filter(v=>F[j].includes(v));let b=S[i]|S[j];if(i===j||!p.length)return b;for(let k=0;k<R.length;k++)if(D[i][k]&&D[j][k]&&p.some(q=>(D[i][k][0]-D[j][k][0])%q!==0))b|=bits[k];return b;}));

const N=X.length, Q=X.map((_,i)=>i).sort((a,b)=>S[b].toString(2).replace(/0/g,"").length-S[a].toString(2).replace(/0/g,"").length);
const good=(L,v=-1)=>{let x=0n;for(let i=0;i<L.length;i++){x|=S[L[i]];if(v>=0)x|=J[L[i]][v];for(let j=0;j<i;j++)x|=J[L[i]][L[j]];}if(v>=0)x|=S[v];return x===ALL;};
let calls=0;const memo=new Map();
function solve(L,F,h,e){
 if(good(L))return true;if(h<=e)return false;
 let pool=Q.filter(x=>!L.includes(x)&&!F.includes(x));
 if(h===e+1){let a=pool.filter(x=>good(L,x));return a.length>=h?{retry:a.slice(0,h).map(i=>X[i])}:false;}
 const key=[L.slice().sort((a,b)=>a-b).join(),F.slice().sort((a,b)=>a-b).join(),h,e].join("/");
 if(memo.has(key))return memo.get(key);calls++;
 if(!e&&h===2){
 for(let a of pool)for(let b of pool)if(a<b&&good([...L,a],b)){const r={probe:X[a],pass:{probe:X[b],pass:true}};memo.set(key,r);return r;}
 memo.set(key,false);return false;
 }
 for(let x of pool){
  const a=e?solve(L,[...F,x],h-1,e-1):null;if(e&&!a)continue;
  const b=solve([...L,x],F,h-1,e);if(!b)continue;const r={probe:X[x],pass:b,erase:a};memo.set(key,r);return r;
 }
 memo.set(key,false);return false;
}
return {tree:solve([],[],LIMIT,2),calls,memo:memo.size};
})(data,5);
if(!feedback.tree)throw Error("no five-attempt tree");
console.log(census,feedback);
```

The [physical prime-anchor frontier](gauss-gilbreath-nineteen-site-full-consistency-exact-eight-banks.md) has different clean edges because a prime site reports a residue, not a gap lower bound. The [mod-5 protection replay](gauss-gilbreath-protected-mod-five-vetoes-three-erasures.md) uses hitting sets of failure supports. The [Frobenius coset block chain](gauss-frobenius-tower-coset-action-block-chain.md) shows why an unlabeled hierarchy can lose legal partners even when it keeps the level. No infinite renewal inference follows here.
