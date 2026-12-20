# Cap six: actual depth-three maximum stays seven through a trillion

**Finite-exact.** Continue [the cap-five sharp record](https://github.com/eliottcassidy2000/math/blob/0f200e6df1d7dad21db710b37c64ef10764d4838/research/shannon-gilbreath-cap-staircase-and-cap-five-sharp-seven-trillion.md) and Euler's [cap-eleven all-maxima replay](https://github.com/eliottcassidy2000/math/blob/daaae541b6e831d9aa3c6590c923216e16749159/research/euler-gilbreath-cap-eleven-height-times-ten.js). Here we ask a different question: can the cap-six extremal or near-extremal wheel words occur as actual consecutive-prime half-gap words? For every start prime at most 10^12, the answer is **no for eight or more positive third-row multiples of three**. Seven is attained by the earlier cap-five witness at 21,166,309,007. This is a restricted finite theorem, not an unrestricted Gilbreath result.

The prior cap staircase gives R=0 maximum 10 and R=1 maximum 2, R=2 maximum 0. Every run of length eight has a length-eight prefix; the complete catalog has three words, and all longer words contain one of them. To make the nested hierarchy visible we also filter each length-nine and length-ten word directly. The wheel is 1155 in the half-gap coordinate, CRT modulus 6,469,693,230 through 29. Every marked prime is sieved through 1999 and then tested exactly by trial division through its square root (sieve limit 1,000,001, sufficient even with trailing offsets). All odd starts ≤2000 are independently screened.

| Length | Half-gap word | CRT classes | Starts tested | Sieve survivors | All-prime starts (skipped primes) |
|---:|---|---:|---:|---:|---|
| 10 | 6515451545156 | 25920 | 4006381 | 56 | none |
| 9 | 651545154515 | 71400 | 11036072 | 327 | none |
| 9 | 515451545156 | 71400 | 11036064 | 323 | none |
| 8 | 65154515451 | 114048 | 17628051 | 1128 | none |
| 8 | 51545154515 | 142560 | 22035047 | 1405 | 851676545497 (+24) |
| 8 | 15451545156 | 114048 | 17628055 | 1193 | 981627917057 (+74) |

There are no all-prime small starts for these six words. The two length-eight all-prime starts are **not adjacent**: the central word misses 851,676,545,521, while the right extension misses 981,627,917,131. Thus a selected-prime model sees an apparent 8-run twice, but the actual gap array sees neither one. This is the same named-coverage distinction as the higher-cap experiment, in a regime where both sides have a complete finite classification. The extra half-gap value 6 gives two additional cells to the admissibility ceiling (8→10), but zero to the actual ceiling through this height (7→7). The global cap-six bound remains ten.

## Replay

```js
const W0=1155, D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
const U=x=>[3,5,7,11].every(p=>x%p!==0);
function graph(H,R){
 let G=new Map;
 for(let u=0;u<W0;u++)if(U(u))
 for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){
  if(!U(u-c)||!U(u-c-b)||!U(u-c-b-a)||D(a,b,c)%3!==R)continue;
  let L=[];
  for(let d=1;d<=H;d++)if(U(u+d)&&D(b,c,d)%3===R&&D(b,c,d)!==D(a,b,c))
   L.push(1000*((u+d)%W0)+100*b+10*c+d);
  G.set(1000*u+100*a+10*b+c,L);
 }
 return G;
}
function maxwalk(G){
 let memo=new Map,active=new Set;
 function h(x){if(memo.has(x))return memo.get(x);
  if(active.has(x))throw Error('cycle');active.add(x);
  let m=0;for(let y of G.get(x))m=Math.max(m,1+h(y));
  active.delete(x);memo.set(x,m);return m;
 }
 let m=-1;for(let x of G.keys())m=Math.max(m,h(x));return m;
}
function catalog(H,R,L){
 let G=graph(H,R),out=new Map;
 function rec(v,w,k,s){
  if(!k){if(!out.has(w))out.set(w,new Set);out.get(w).add(s);return;}
  for(let u of G.get(v))rec(u,w+(u%10),k-1,s);
 }
 for(let v of G.keys()){
  let w=String(v%1000),s=(Math.floor(v/1000)-[...w].reduce((z,c)=>z+ +c,0)+W0)%W0;
  rec(v,w,L,s);
 }
 return out;
}
const expected=[[-1,-1,-1],[0,-1,-1],[0,0,0],[0,0,0],[8,0,0],[10,2,0],[14,7,0],[27,7,6],[28,9,6]];
for(let H=1;H<=9;H++)for(let R=0;R<3;R++)
 if(maxwalk(graph(H,R))!==expected[H-1][R])throw Error('wheel');
const flag=new Uint8Array(1000002),ps=[];
for(let p=2;p<flag.length;p++)if(!flag[p]){ps.push(p);for(let j=p*p;j<flag.length;j+=p)flag[j]=1;}
function least(n){for(let p of ps){if(p*p>n)return 0;if(n%p===0)return p;}throw Error('bound');}
function scan(w,phase,X){
 let o=[0];for(let g of w)o.push(o.at(-1)+2*+g);
 let os=new Set(o),A=[...phase].map(s=>{let a=2*s%1155;return a%2?a:a+1155;});
 let W=2310;
 for(let p of [13,17,19,23,29]){
  let B=[];for(let a of A)for(let j=0;j<p;j++){let b=a+j*W;if(o.every(x=>(b+x)%p))B.push(b);}
  A=B;W*=p;
 }
 const block=ps.filter(p=>p>=31&&p<2000);
 const tab=block.map(p=>{let a=new Uint8Array(p);for(let x of o)a[(p-x%p)%p]=1;return a;});
 let tested=0,live=0,allPrime=[],adj=[],maxReject=0,small=[];
 function inspect(n,recordSmall=false){
  for(let x of o){let d=least(n+x);if(d){if(!recordSmall)maxReject=Math.max(maxReject,d);return;}}
  let missing=[];for(let x=2;x<o.at(-1);x+=2)if(!os.has(x)&&!least(n+x))missing.push(x);
  if(recordSmall){small.push([n,missing]);return;}
  allPrime.push([n,missing]);if(!missing.length)adj.push(n);
 }
 for(let a of A)for(let n=a;n<=X;n+=W){if(n<=2000)continue;tested++;
  let ok=true;for(let i=0;i<block.length;i++)if(tab[i][n%block[i]]){ok=false;break;}
  if(!ok)continue;live++;inspect(n);
 }
 for(let n=3;n<=2000;n+=2)inspect(n,true);
 return {w,classes:A.length,tested,live,allPrime,adj,maxReject,small};
}

const result=[];
for(let L of [10,9,8])for(let [w,p] of catalog(6,0,L))result.push([L,scan(w,p,1e12)]);
const expectedResult=[[10,{"w":"6515451545156","classes":25920,"tested":4006381,"live":56,"allPrime":[],"adj":[],"maxReject":711371,"small":[]}],[9,{"w":"651545154515","classes":71400,"tested":11036072,"live":327,"allPrime":[],"adj":[],"maxReject":899009,"small":[]}],[9,{"w":"515451545156","classes":71400,"tested":11036064,"live":323,"allPrime":[],"adj":[],"maxReject":711371,"small":[]}],[8,{"w":"65154515451","classes":114048,"tested":17628051,"live":1128,"allPrime":[],"adj":[],"maxReject":943699,"small":[]}],[8,{"w":"51545154515","classes":142560,"tested":22035047,"live":1405,"allPrime":[[851676545497,[24]]],"adj":[],"maxReject":909409,"small":[]}],[8,{"w":"15451545156","classes":114048,"tested":17628055,"live":1193,"allPrime":[[981627917057,[74]]],"adj":[],"maxReject":972197,"small":[]}]];
if(JSON.stringify(result)!==JSON.stringify(expectedResult))throw Error("certificate mismatch");
console.log(JSON.stringify(result,null,2));
```

The three length-eight words, two length-nine words and one length-ten word are obtained by exact path enumeration, not only by truncating an extremizer. The small-prime test covers exceptional starts independently of the unit wheel.
