# The cap-108 ten-site word needs exactly 35 additional CRT guards

For the [ten-site word and forced holes](https://github.com/eliottcassidy2000/math/blob/0b04896c37d082af66a2febd000e31b8d24f5cee/research/littlewood-gilbreath-ten-site-108-cap-prime-and-guard-replay.md), the exact modular preblocking cost after 3,5,7 is **35**. This closes the [32–36 overlap bracket](https://github.com/eliottcassidy2000/math/blob/684f453dead4abca07652ecd56b341ad94d1bf19/research/gilbreath-cap108-guard-budget-weighted-overlap-32-36.md). The upper bank changes many choices from the old rigid near-cover. It has 34 multi-site guards and one private singleton, at half-slot 130 via prime 277.

For the lower bound I adapted [Hadamard's promotion and rainbow-matching replay for cap 144](https://github.com/eliottcassidy2000/math/blob/3a9849bd0325db4cc6e29d2f6a189f0612d51c71/research/gilbreath-cap144-rainbow-matching-guard-budget-40-42.md) to the cap-108 site data. The algorithm below is that same exact reduction with a different support, not a numerical optimizer certificate. The 35-prime upper bank was found with integer programming and is checked by direct exact remainders.

Take a hypothetical plan of k guards. Visit its primes in increasing order, promoting any chosen hole covering at least three sites not already covered by promoted guards. Deferred choices never cover more than two sites left at the end. Assign every residual site to one deferred choice that covers it. Choices assigned two sites form a matching of residual sites with distinct prime colors; those assigned only one can be replaced with fresh singletons. Conversely a rainbow matching and private singleton guards extend a promotion trace. If a trace promotes t choices covering u sites, its scalar excess u−2t must at least equal 115−2k; after that, the allowed number of unmatched residual sites is u−2t−(115−2k).

For k=34, enumerate the possible promoted choices and prune when even the sum of all future individual maximum gains would miss the scalar excess. This sum is an upper bound even if some future guards collide on the same site. Exactly 20,182 traces pass; 17,622 fail by isolated vertices, and the remaining 2,560 fail the exact rainbow matching search. The exact negative replay has 4,102,440 promotion nodes and 9,744 matching nodes. Fresh primes and skipped guards are included through the permitted-singleton count. The exact positive verification checks all 115 required sites and all 10 marked sites. Reflection preserves both assertions. The modular plan does not establish an observed consecutive-prime occurrence.

```js
function test(k){
const W=[0,12,24,60,102,151,205,259,265,271],H=271,F=[[3,2],[5,3],[7,1]],X=[...Array(H+1).keys()].filter(i=>!W.includes(i)&&!F.some(([p,r])=>i%p===r));
const isp=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const P=[...Array(H+1).keys()].filter(p=>p>=11&&isp(p));
const B=P.map(p=>[p,[...Array(p).keys()].filter(r=>W.every(x=>x%p!==r)).map(r=>{let L=[],A=new Int32Array(5),M=0n;for(let i=0;i<X.length;i++)if(X[i]%p===r){L.push(i);A[i>>>5]|=1<<(i&31);M|=1n<<BigInt(i);}return {r,L,A,M};}).filter(a=>a.L.length>=2).sort((a,b)=>b.L.length-a.L.length)]);
const b16=new Uint8Array(65536);for(let i=1;i<65536;i++)b16[i]=b16[i>>>1]+(i&1);
function pc(a){return b16[a&65535]+b16[a>>>16];}
function bc(a){let x=0;while(a){a&=a-1n;x++;}return x;}
const J=B.filter(([p,V])=>V.some(a=>a.L.length>=3)).map(([p,V])=>[p,V.filter(a=>a.L.length>=3)]);
const min=X.length-2*k;let N=0,leaf=0,isofail=0,matchfail=0,matchNodes=0,yes=null,plan=[],used=new Set(),full=(1n<<BigInt(X.length))-1n;
function evaluate(score,M){leaf++;let rem=full^M,spare=score-min;const G=Array.from({length:X.length},()=>[]),bits=X.map((_,i)=>1n<<BigInt(i));
for(const [p,V] of B)if(!used.has(p))for(const a of V){let lm=a.M&rem;if(lm&&bc(lm)===2){let [i,j]=a.L.filter(i=>lm&bits[i]);G[i].push([j,p,a.r]);G[j].push([i,p,a.r]);}}
let iso=0;for(let i=0;i<X.length;i++)if((rem&bits[i])&&!G[i].length)iso++;
if(iso>spare){isofail++;return;}
let sol=[],failed=new Set();
function go(R,b){matchNodes++;if(b<0)return false;if(!R)return true;let rr=R.toString(36)+":"+b+":"+[...used].sort((a,b)=>a-b).join(",");if(failed.has(rr))return false;
let m=-1,L=null;for(let i=0;i<X.length;i++)if(R&bits[i]){let v=G[i].filter(([j,p])=>(R&bits[j])&&!used.has(p));if(!L||v.length<L.length){m=i;L=v;if(!L.length)break;}}
R^=bits[m];for(let [j,p,r] of L){used.add(p);sol.push([p,r]);if(go(R^bits[j],b)){used.delete(p);return true;}sol.pop();used.delete(p);}
if(b){sol.push([null,X[m]]);if(go(R,b-1))return true;sol.pop();}failed.add(rr);return false;}
if(go(rem,spare)){yes={plan:plan.slice(),sol,score};}else matchfail++;}
function visit(i,score,C,M){N++;if(yes)return;let hi=score;for(let j=i;j<J.length;j++){let m=2;for(const a of J[j][1]){if(a.L.length<=m)break;let x=0;for(let t=0;t<5;t++)x+=pc(a.A[t]&~C[t]);if(x>m)m=x;}hi+=m-2;}if(hi<min)return;
if(i===J.length){evaluate(score,M);return;}
const [p,V]=J[i];for(const a of V){let dc=0;for(let t=0;t<5;t++)dc+=pc(a.A[t]&~C[t]);if(dc<=2)continue;plan.push([p,a.r]);used.add(p);visit(i+1,score+dc-2,C.map((v,j)=>v|a.A[j]),M|a.M);used.delete(p);plan.pop();if(yes)return;}
visit(i+1,score,C,M);}
visit(0,0,new Int32Array(5),0n);return {k,N,leaf,isofail,matchfail,matchNodes,yes};
}
const z=test(34);
if(z.N!==4102440||z.leaf!==20182||z.isofail!==17622||
   z.matchfail!==2560||z.matchNodes!==9744||z.yes)throw Error(JSON.stringify(z));
const A=[[11,10],[13,1],[17,13],[19,17],[23,19],[29,13],[31,15],[37,17],[41,31],[43,27],[47,4],[53,8],[59,37],[61,6],[67,2],[73,25],[79,18],[83,11],[89,32],[97,84],[101,34],[103,23],[107,52],[109,75],[113,11],[127,45],[131,16],[139,117],[149,82],[151,9],[157,90],[167,7],[191,49],[223,39],[277,130]];
const V=[0,12,24,60,102,151,205,259,265,271];
const U=Array.from({length:272},(_,i)=>i).filter(i=>!V.includes(i)&&i%3!==2&&i%5!==3&&i%7!==1);
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
if(U.length!==115||A.length!==35||new Set(A.map(a=>a[0])).size!==35||
   A.some(([p,h])=>!prime(p)||p<11||V.some(x=>x%p===h))||
   U.some(x=>!A.some(([p,h])=>x%p===h)))throw Error('35 bank');
console.log(z, A.length);


```

Archive mechanisms: [overlap charges](https://github.com/eliottcassidy2000/abstract-structures/blob/bb53d871383d8ffd333d98ccc75a50fcae95a5da/abstract-concepts/weighted-guard-slack-charges-overlap-exactly.md) indicate when to move past capacity; [fixed-site palette geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/150c3a2d0768dfdfe09946dad8b4bf946f33a670/abstract-concepts/palette-trades-centers-spacings-and-global-cycle.md) keeps the marked edge color while certifying a global condition; [CRT overlap](https://github.com/eliottcassidy2000/math/blob/861950568093067476c0f300e76526759386b673/research/collatz-pell-mixed-reports-signed-crt-consistency.md) separates permitted choices from their ability to coexist.
