# Eight remains necessary with any adaptive precision on five labels

The [joint eight-read tree](https://github.com/eliottcassidy2000/math/commit/4dea56fcfa55cfbf402e43fbad9bcbc70bda767b) waits to ask an exact integer seam sum until only a converse pair remains. Is seven possible if we can use exact sums earlier, or even for every query? **No.** The model here permits either sum modulo four or exact sum, at cost one per query, for any of the fifteen seams. An exact query can simulate a modular query by reducing its answer, so a lower bound for exact sums alone is a lower bound for all interleavings.

Keep all 1,024 binary boards as separate candidates. Split on exact counts 0,1,2,3,4, and run the finite decision recursion over live subsets and remaining depth. Reject any state with more than 5^b candidates at depth budget b. Transitivity of vertex relabeling on the fifteen seams allows fixing the first query. The replay rejects depths 5, 6 and 7 and constructs an eight-read tree. It examines 7,160 additional nonterminal states for the depth-seven test after memoizing the depth-five and depth-six failures. The eight-read mixed tree therefore attains the exact optimum while using no exact sums except at the 16 marked types that need one.

```js
const result = (() => {
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
const V=[0,1,2,3,4],E=[];for(const j of V)for(let i=0;i<j;i++)E.push([i,j]);
const edge=(a,b)=>E.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));
const S=[];
for(const i of V){const u=V.filter(x=>x!==i);for(const j of [1,2,3]){
 const a=[u[0],u[j]],b=u.filter(x=>!a.includes(x));
 S.push({a,b,mask:a.flatMap(x=>b.map(y=>1<<edge(x,y))).reduce((x,y)=>x|y,0)});
}}
const F=Array.from({length:1024},(_,x)=>S.map(({mask})=>pc(x&mask)));

const R=[...new Map(F.map(r=>[r.join(''),r])).values()];
const masks=S.map((_,j)=>Array.from({length:5},(_,a)=>R.reduce((m,x,i)=>x[j]===a?m|(1n<<BigInt(i)):m,0n)));
const T=Uint8Array.from({length:65536},(_,i)=>pc(i)), mb=new Map();
function count(x){if(mb.has(x))return mb.get(x);let n=0;for(let y=x;y;y>>=16n)n+=T[Number(y&65535n)];mb.set(x,n);return n;}
const all=(1n<<BigInt(R.length))-1n, fail=new Map(), win=new Map(), choice=new Map();let checked=0;
function go(A,b){
 const n=count(A);if(n<=1)return true;if(b===0||n>5**b)return false;
 if((fail.get(A)??-1)>=b)return false;if((win.get(A)??99)<=b)return true;
 checked++;const opts=[];
 for(let j=0;j<(A===all?1:15);j++){
 const C=masks[j].map(x=>x&A).filter(Boolean);if(C.length<=1)continue;C.sort((x,y)=>count(y)-count(x));
 if(count(C[0])<=5**(b-1))opts.push([j,C]);}
 opts.sort((a,b)=>count(a[1][0])-count(b[1][0]));
 for(const [j,C] of opts)if(C.every(x=>go(x,b-1))){win.set(A,b);choice.set(A,j);return true;}
 fail.set(A,b);return false;
}
const res=[];for(let b=5;b<=9;b++){const start=checked;const w=go(all,b);res.push([b,w,checked-start]);if(w)break;}
function dist(A,k,out){if(count(A)===1){out[k]=(out[k]??0)+1;return;}const j=choice.get(A);if(j===undefined)throw Error('missing');for(let x of masks[j])if(x&A)dist(x&A,k+1,out);}
const hist={};dist(all,0,hist);
return {N:R.length,res,hist,root:choice.get(all),cache:[mb.size,fail.size]};
})();
if (result.N!==1024 || JSON.stringify(result.res.map(row=>row.slice(0,2)))!=='[[5,false],[6,false],[7,false],[8,true]]') throw Error(JSON.stringify(result));
console.log(result);
```
