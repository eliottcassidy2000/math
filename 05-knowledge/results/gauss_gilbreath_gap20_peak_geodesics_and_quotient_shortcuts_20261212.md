# Gap-20: physical geodesics need two temporary sites, not extra binary depth

This refines [Kaczynski's 31-peak exchange graph](https://github.com/eliottcassidy2000/math/commit/efcac76559e1446917a7d3e17711a4e2b27941c3), [Hardy's depth-13 bridges](https://github.com/eliottcassidy2000/math/commit/37a21cb173c3efec12bffde0f1750b626172fb54), and [Euler's CRT one-coordinate move dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1797072483911779). Work in one orientation, retain **all six** original marked shapes throughout, and allow a delete, insert, or one-for-one swap as one action. Every intermediate must be residue-admissible. Binary depth is the first absolute-difference row with entries all in ${"{0,1}"} for the half-gap row.

Write d for the number of sites in either endpoint but not the other. The exact shortest cross-component path costs **d+2 actions**, and it can always stay at size at least **198** and at binary depth no greater than the worse endpoint. Thus the 130 cross pairs split as follows.

|Endpoint distance d|Pairs|Shortest actions|
|---:|---:|---:|
|3|4|5|
|4|36|6|
|5|90|7|

Within a component, 114 pairs have distance one and 220 have distance two, all attained at full size and without exceeding the worse endpoint depth. The one remaining within-component pair is the pair of pendent edges: d=2, three actions, and one may drop only to 199. At full size it also has an ordinary three-swap path.

**Two strict failures of the compressed metric.** Give the 114 ordinary peak edges cost one and the four prime-61 peak bridges cost five. Even with no horizon cap, this weighted 31-node graph overestimates two physical distances: the peak with extra omission 844 to each pendent peak costs eight in the compressed graph but seven physically. The comparison still holds with the worse endpoint depth cap. One physical route, starting at the 844 peak and ending at the {540,706} pendent peak, deletes 1134 and 280, swaps out 36 for 444, 706 for 1054, and 540 for 1176, then inserts 844 and 78. For the other pendent peak replace 706,540 by 1458,960 respectively. All numbers are ordinary offsets.

**Why the certificate is exact.** Ignore already cleared residue clauses and remove clauses' candidate classes intersecting a protected site. The resulting six clauses have 2,4,3,9,11,11 usable classes, respectively, after omitting classes larger than ten. An omitted set of size at most ten is feasible exactly when it contains a whole candidate class at every clause. Exhaust all unions of size at most nine, adding one free site to every size-eight omission. This yields 31 size-200 and 2,325 size-199 states containing all six originals. A common rank-one deletion key certifies swap adjacency; the two peak-containing components have 5 and 26 peaks. Crossing therefore needs at least two temporary deletions followed by two insertions. If a path uses t swaps and u single actions, then 2t+u≥2d and u≥4, so t+u≥d+2.

For the constructive upper bound, restrict to monotone flips of the symmetric difference: never alter a common site, and change each differing bit once. There are at most 2^10 states per pair. Process by remaining difference bits; the three moves consume one bit on either side or one on each. Reject inadmissible states, states below the size floor, and states exceeding the endpoint depth cap. The recurrence returns the shortest distance and its multiplicity. It reaches the lower bound on every cross pair. The complete weighted-peak check isolates the two strict failures above. This is a finite marked residue model and does not assert prime occurrences.

For the matrix/tournament dictionary, the endpoints are Boolean rows, the CRT labels read a quotient move, and the physical metric uses the face of the Boolean cube spanned by the endpoint difference. The two failures separate exact peak adjacency from exact lifting cost, even after assigning the correct price to every quotient edge.

## Exact replay (JavaScript)

```js

const w = "572919291999875765732795697327516951695361596153697987996591635765732795:59765732799899787956997875765736597215787536373839";
const bank=[];
for(const a of [0,1])for(const b of [0,1,2]){
 const v=[...w];
 if(a){v[47]="9";v[49]="3";}
 if(b===1){v[92]=":";v[93]="5";}
 if(b===2){v[89]="9";v[90]="7";}
 bank.push(v.join(""),v.reverse().join(""));
}

const P=[];for(let p=2;p<=737;p++)if(P.every(q=>p%q))P.push(p);
const A=bank.map(w=>{const a=[0];for(const c of w)a.push(a.at(-1)+(c===":"?10:Number(c)));return a;});
const data={P,A};


const X=A.filter((_,i)=>i%2===0);
const union=[...new Set(X.flat())].sort((a,b)=>a-b);
const forced=P.filter(p=>p>2).map(p=>[p,Array.from({length:p},(_,i)=>i).filter(i=>!X[0].some(x=>x%p===i))]).filter(([p,a])=>a.length===1).map(([p,a])=>[p,a[0]]);
const U=Array.from({length:738},(_,i)=>i).filter(i=>!forced.some(([p,r])=>i%p===r));
const bit=U.map((_,i)=>1n<<BigInt(i)), mask=xs=>xs.reduce((s,x)=>s|bit[U.indexOf(x)],0n),count=x=>{let i=0;for(;x;x&=x-1n)i++;return i;};


const L=[[78,444,576,828,1054,1176,1234,148],[78,444,576,828,1054,1176,1234,504],[78,444,576,828,1054,1176,1234,804],[78,444,576,828,1054,1176,1234,1078],[78,444,576,828,1054,1176,1234,844]].map(s=>mask(s.map(x=>x/2))),R=[[36,280,576,828,1134,1234,148,16],[36,280,576,828,1134,1234,148,594],[36,280,576,828,1134,1234,148,706],[36,280,576,828,1134,1234,148,1054],[36,280,576,828,1134,1234,148,1114],[36,280,576,828,1134,1234,148,1458],[36,280,576,828,1134,1234,504,16],[36,280,576,828,1134,1234,504,594],[36,280,576,828,1134,1234,504,706],[36,280,576,828,1134,1234,504,1054],[36,280,576,828,1134,1234,504,1114],[36,280,576,828,1134,1234,504,1458],[36,280,576,828,1134,1234,804,16],[36,280,576,828,1134,1234,804,594],[36,280,576,828,1134,1234,804,706],[36,280,576,828,1134,1234,804,1054],[36,280,576,828,1134,1234,804,1114],[36,280,576,828,1134,1234,804,1458],[36,280,576,828,1134,1234,1078,16],[36,280,576,828,1134,1234,1078,594],[36,280,576,828,1134,1234,1078,706],[36,280,576,828,1134,1234,1078,1054],[36,280,576,828,1134,1234,1078,1114],[36,280,576,828,1134,1234,1078,1458],[36,280,576,828,1134,1234,540,706],[36,280,576,828,1134,1234,960,1458]].map(s=>mask(s.map(x=>x/2)));
const decode=a=>U.flatMap((x,i)=>a&bit[i]?[2*x]:[]);
const cons=[...new Set(X.flat())], N=mask(cons);
const primeClasses=P.filter(p=>p>2).map(p=>Array.from({length:p},(_,i)=>mask(U.filter(x=>x%p===i)))).filter(h=>h.every(Boolean)).map(h=>h.filter(s=>s!==0n && !(s&N)&&count(s)<=10));
const ok=a=>primeClasses.every(h=>h.some(s=>(s&a)===s));
if(![...L,...R].every(ok))throw Error("peak");

const peak=[...L,...R], memo=new Map();
function depth(s){if(memo.has(s))return memo.get(s);
  const u=U.filter((x,i)=>!(s&bit[i]));
  let g=u.slice(1).map((x,i)=>x-u[i]), k=0;
  while(g.some(x=>x>1)){g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));k++}
  memo.set(s,k);return k;
}
const le=[new Set(),new Set()];
const gs=primeClasses.slice().sort((a,b)=>a.length-b.length);
function sweep(i,s){let k=count(s);if(k>9)return;if(i===gs.length){if(k<8)throw Error("size exceeds 200");le[k-8].add(s);return;}for(const t of gs[i])sweep(i+1,s|t)}
sweep(0,0n);
for(const a of le[0]) for(const x of bit)if(!(x&(N|a)))le[1].add(a|x);
const board=[...le[0],...le[1]],index=new Map(board.map((a,i)=>[a,i])),parent=board.map((_,i)=>i),top=new Map();
function root(i){while(parent[i]!==i)i=parent[i]=parent[parent[i]];return i;}
function join(i,j){parent[root(i)]=root(j);}
for(let i=0;i<board.length;i++)for(const x of bit.filter(x=>x&board[i])){const k=board[i]^x;if(index.has(k))join(i,index.get(k));if(top.has(k))join(i,top.get(k));else top.set(k,i);}
const hist={};for(const a of peak){const k=root(index.get(a));hist[k]=(hist[k]||0)+1;}
if(le[0].size!==31||le[1].size!==2325||Object.values(hist).sort((a,b)=>a-b).join()!=="5,26"||!L.every(a=>root(index.get(a))===root(index.get(L[0])))||!R.every(a=>root(index.get(a))===root(index.get(R[0])))) throw Error("retreat lower bound");
const distHist={}, floorHist={}, detours=[], frontier={};let states=0;
for(let ia=0;ia<peak.length;ia++)for(let ib=ia+1;ib<peak.length;ib++){
 const a=peak[ia], b=peak[ib], d=count(a&~b), T=Math.max(depth(a),depth(b)); 
 const V=bit.filter(x=>x&(b&~a)),W=bit.filter(x=>x&(a&~b));
 function scan(cap,retreat){
  const c=new Map([[a,[0,1]]]);
  function recur(s,i,j){
   if(c.has(s))return c.get(s);
   if(i-j<0||i-j>retreat||!ok(s)||depth(s)>cap)return [Infinity,0];
   states++;
   let h=Infinity,k=0;
   function visit(t,ii,jj){const [m,n]=recur(t,ii,jj);if(m+1<h){h=m+1;k=n}else if(m+1===h)k+=n;}
   if(i)for(const x of V)if(x&s)visit(s^x,i-1,j);
   if(j)for(const y of W)if(!(y&s))visit(s|y,i,j-1);
   if(i&&j)for(const x of V)if(x&s)for(const y of W)if(!(y&s))visit((s^x)|y,i-1,j-1);
   const v=[h,k];c.set(s,v);return v;
  }
  return recur(b,d,d);
 }
 const [h,n]=scan(Infinity,2);
 const [g,m]=scan(T,2);
 const group=ia<5&&ib>=5?"cross":"within";
 const key=[group,d,h,g].join("/");
 distHist[key]=(distHist[key]||0)+1;
 if(g!==h)detours.push([ia,ib,T,h,g]);
 let b0=0;while(b0<=2&&!Number.isFinite(scan(T,b0)[0]))b0++;
 const fk=group+"/"+b0;frontier[fk]=(frontier[fk]||0)+1;
 if(!Number.isFinite(g)){let w=T;while(!Number.isFinite(scan(w,2)[0])&&w<60)w++;floorHist[w]=(floorHist[w]||0)+1;}
}
const ans={distHist,floorHist,detours,frontier,states,peakdepth:peak.map(depth)};
console.log(ans);
if(Object.keys(detours).length||Object.keys(floorHist).length||
 JSON.stringify(distHist)!=='{"within/1/1/1":114,"cross/4/6/6":36,"cross/3/5/5":4,"cross/5/7/7":90,"within/2/2/2":220,"within/2/3/3":1}'||
 JSON.stringify(frontier)!=='{"within/0":334,"cross/2":130,"within/1":1}')throw Error("distance ledger");
const exceptional=[];
for(let a=0;a<31;a++)for(let b=a+1;b<31;b++){
 const T=Math.max(depth(peak[a]),depth(peak[b]));
 const D=peak.map(()=>Infinity);D[a]=0;const seen=new Set();
 for(let k=0;k<31;k++){
  let i=-1;for(let t=0;t<31;t++)if(!seen.has(t)&&(i<0||D[t]<D[i]))i=t;
  if(!Number.isFinite(D[i]))break;seen.add(i);
  for(let j=0;j<31;j++)if(depth(peak[j])<=T){
   const d=count(peak[i]&~peak[j]);
   if(d===1||(d===3&&((i<5)!==(j<5))))D[j]=Math.min(D[j],D[i]+(d===1?1:5));
  }
 }
 const d=count(peak[a]&~peak[b]);
 const exact=a<5&&b>=5?d+2:d+(a===29&&b===30?1:0);
 if(D[b]!==exact)exceptional.push([a,b,T,D[b],exact]);
}
if(JSON.stringify(exceptional)!=="[[4,29,15,8,7],[4,30,16,8,7]]")throw Error("compressed exception");
console.log(exceptional);

```
