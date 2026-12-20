# Constructive upper bounds on the two period-720 third-target deficits

[Hadamard's integer-weight exclusions](./hadamard-obstinate-third-target-period720-both-weighted-exclusions.md) prove lower bounds 3 and 14 for N−2 and N+4 in the fixed independently shifted gap-two pair construction. Here are complementary constructive covers, giving the finite brackets
[
 3\le \delta_{-2}\le5,\qquad 14\le\delta_{+4}\le20.
]
Neither upper bound is asserted sharp. Both witnesses use the **same** 19-guard parent phase template, the same two old spare primes 61681 and 4278255361, and all eighteen new primes. Only the two pair origins and the guard placements differ.

## A smaller structural search

After the coupled old-spare capacity pass, the holes at N−2 lie in two residue classes mod 3. A new order is 3g with g|240 and v3(g)=1. The new phase is equivalent to one selected residue r mod9 and one selected residue a mod g with r=a mod3. On the residual old holes, it therefore fills a single residue class in one of six nonempty CRT lanes. This allows constructive search by local reallocation of whole residue classes, rather than arbitrary phase guesses. The same reduction works for N+4, including any nonempty mod-3 class. Translating the hole board modulo 240 preserves the old-spare and new-prime option banks exactly; at the independent-capacity threshold for N−2, 1472 distinct boards reduce to only 21 such shapes.

The exact upper certificates are below. For N−2 the missing phases are 129, 233, 417, 473, 597. For N+4 they are 20, 25, 49, 157, 185, 229, 272, 277, 337, 349, 416, 452, 500, 505, 517, 529, 560, 589, 596, 637. These upper endpoints were obtained by coordinate ascent on the named lane choices, then checked by direct replay. A failed heuristic iteration is not a lower-bound proof.

```js
const template=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18],[257,16,7,15],[97,48,15,39],[673,48,47,23],[394783681,240,78,198],[46908728641,240,198,78]];
const newBank=[{"p":"73","d":9},{"p":"19","d":18},{"p":"37","d":36},{"p":"109","d":36},{"p":"631","d":45},{"p":"23311","d":45},{"p":"433","d":72},{"p":"38737","d":72},{"p":"18837001","d":90},{"p":"577","d":144},{"p":"487824887233","d":144},{"p":"181","d":180},{"p":"54001","d":180},{"p":"29247661","d":180},{"p":"168692292721","d":360},{"p":"469775495062434961","d":360},{"p":"8369281","d":720},{"p":"750016890283777055704738227247474485366338380663681","d":720}];
const cases=[
 {t:-2,x:10,y:40,old:[13,33],phase:[2,14,12,8,24,42,0,62,59,108,36,168,9,89,309,117,657,237],missing:[129,233,417,473,597]},
 {t:4,x:40,y:12,old:[5,65],phase:[8,11,31,19,32,41,43,7,59,121,56,37,95,109,320,97,709,169],missing:[20,25,49,157,185,229,272,277,337,349,416,452,500,505,517,529,560,589,596,637]}
];
const mod=(a,p)=>(a%p+p)%p;
function inv(x,m){let a=m,b=mod(x,m),u=0n,v=1n;while(b){let q=a/b;[a,b]=[b,a-q*b];[u,v]=[v,u-q*v]}if(a!==1n)throw Error("not coprime");return mod(u,m)}
const rails=[1,0].map(s=>template.filter((g,j)=>Array.from({length:240},(_,e)=>e).some(e=>e%g[1]===g[2+s]&&!template.some((h,i)=>i!==j&&e%h[1]===h[2+s]))));
if(rails[0].length!==13||rails[1].length!==7||rails[0].filter(g=>rails[1].includes(g)).map(g=>g[0]).join()!=="3")throw Error("parent rails");
for(const c of cases){
 const congr=new Map([[2n,1n]]);
 const add=(p,v)=>{v=mod(v,p);if(congr.has(p)&&congr.get(p)!==v)throw Error("inconsistent lift");congr.set(p,v)};
 for(let j=0;j<2;j++)for(let g of rails[j]){
   let p=BigInt(g[0]),d=g[1],e=(g[3-j]+(j?c.y:c.x))%d;
   add(p,(1n<<BigInt(e))-BigInt(2*j));
 }
 add(61681n,(1n<<BigInt(c.old[0]))-BigInt(c.t));
 add(4278255361n,(1n<<BigInt(c.old[1]))-BigInt(c.t));
 for(let i=0;i<newBank.length;i++)add(BigInt(newBank[i].p),(1n<<BigInt(c.phase[i]))-BigInt(c.t));
 let k=1n,M=2n;
 for(const [p,v]of congr)if(p!==2n){k+=M*mod((v-k)*inv(M,p),p);M*=p}
 const primes=[...congr.keys()].filter(p=>p!==2n);
 const miss=[];for(let e=0;e<720;e++)if(!primes.some(p=>mod(k+BigInt(c.t)-(1n<<BigInt(e)),p)===0n))miss.push(e);
 if(miss.join()!==c.missing.join())throw Error("third-target mismatch");
 for(let j=0;j<2;j++)for(let e=0;e<240;e++){
   // Each source rail guards its own member, after the independent translation.
   if(!rails[j].some(g=>mod(k+BigInt(2*j)-(1n<<BigInt(e)),BigInt(g[0]))===0n))throw Error("pair mismatch");
 }
}
```

The two independent origin choices are visible on the same torus seam. The quotient by translation keeps an actual residual mask (not a scalar shortage), and the mod-9 lane split restores the physical positions of each lifted hole. This is the same distinction as preserving named tournament arcs across a metagraph quotient, and as the old Ferrers staircase versus its area. These brackets concern the fixed pair family only; obstinate triples in general remain open in this construction.
