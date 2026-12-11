# Paley(59) has an exact three-external-vertex motif amplifier

The [one-external-vertex Frobenius test](https://github.com/eliottcassidy2000/math/commit/93a68354593ede299492d51b77392e9ba58083c0) leaves equal-trace cyclic markings unresolved. Equality can persist through **two** external vertices. The cyclic triples \(S=\{0,1,8\}\) and \(T=\{0,1,18\}\) in Paley(59) have the same marked attachment decks for zero, one and two outside vertices. They differ on a strong prime quotient with three outside vertices, with counts **119 versus 133**.

Consequently, if equal-order children \(A,B\) first differ in directed motif order \(d\) and have a nonzero strong witness \(F\) at that order, placing \(B\) on \(S\) or \(T\) and \(A\) elsewhere gives first ordinary and first strong motif differences at **\(3d+3\)**. This is a larger additive delay per triangle substitution, not an improved asymptotic exponent or a claim about converse-folded decks.

## Exact attachment experiment

Use the orientation \(i\to j\) when \(j-i\) is a nonzero square modulo 59. List the marks in cyclic order. An external vertex is encoded by its three incoming indicators from the marks. For a pair, sort the two vertices by their directed arc (source first), then take the minimum encoding under simultaneous cyclic shift of the marks. For a triple, retain its internal three arc bits and the three incoming codes, and minimize over external permutations and simultaneous mark rotations.

The affine-square group is transitive on directed arcs, so every cyclic triple orbit has a representative \((0,1,b)\). Computing the orbit labels and attachment decks below finds no two-attachment collision between distinct cyclic triple orbits at \(p=7,11,19,23,31,43,47\). At \(p=59\) our pair is the first such collision in this prime range. The six-vertex witness has three marks followed by three unmarked vertices and outneighbor bitmasks \([10,4,1,38,15,23]\). It is strongly connected and has no proper modules other than singletons, both checked by the replay.

## Why this gives the exact motif order

Expand the marked child decks as the \(A\)-deck plus the difference \(\Delta\). Terms using fewer than three copies of \(\Delta\) agree in the two substitutions: the affine-square group is transitive on points and arcs, hence on singleton and unordered pair slots. This cancellation is independent of how many other slots the motif uses. Three difference factors need at least \(3d\) selected vertices. Below \(3d+3\), at most two unmarked slots can contribute; the equal marked attachment decks give a term-by-term match (including choices that select two vertices in one outside slot or use more than \(d\) vertices in a marked slot).

At order \(3d+3\), the terms using at most two unmarked slots still cancel. The others must use exactly \(d\) vertices in each marked slot and one in each of three outside slots. In the six-vertex witness quotient substitute \(F\) in the three marked slots. Its six maximal proper modules are the three \(F\)-blocks and the three singletons. Indeed, a module meeting more than one but not all quotient slots would project to a proper quotient module. A proper module meeting every slot is impossible because a vertex it omits sees both directions to touched slots, by strong connectivity of the quotient. Thus the motif identifies its marked blocks (of size \(d>1\)) intrinsically. The surviving motif gap is exactly \((119-133)|A|^3\Delta(F)^3\) with the indicated ordering of the boards. Its quotient is strong, and the substituted motif is strong as well.

## Standalone exact replay (Node.js)

~~~js
function attachments(p,M){
 const R=new Uint8Array(p);
 for(let i=1;i<p;i++)R[i*i%p]=1;
 const ar=(a,b)=>R[(b-a+p)%p];
 const rot=x=>((x<<1)&7)|(x>>2);
 const can=(x,y)=>Math.min((x<<3)|y,(rot(x)<<3)|rot(y),(rot(rot(x))<<3)|rot(rot(y)));
 const O=[];
 for(let v=0;v<p;v++)if(!M.includes(v))O.push([v,M.reduce((t,m,i)=>t|(ar(m,v)<<i),0)]);
 const first=Array(8).fill(0),pair=Array(64).fill(0);
 for(const [x,a] of O){
  first[Math.min(a,rot(a),rot(rot(a)))]++;
  for(const [y,b] of O)if(ar(x,y))pair[can(a,b)]++;
 }
 return [first.join(","),pair.join(",")];
}
function test(p){
 const R=new Uint8Array(p);for(let i=1;i<p;i++)R[i*i%p]=1;
 const sq=[...R.keys()].filter(i=>R[i]);
 const orb=a=>sq.flatMap(q=>a.map(h=>a.reduce((t,x)=>t|1n<<BigInt((x-h+p)*q%p),0n))).reduce((x,y)=>x<y?x:y);
 const D=new Map();
 for(let a=1;a<p;a++)if(R[a])for(let b=1;b<p;b++)if(R[(b-a+p)%p]&&R[p-b]){
  const M=[0,a,b],q=String(orb(M));if(!D.has(q))D.set(q,[q,M,...attachments(p,M)]);
 }
 const H=new Map(),I=new Map();
 for(const [q,M,C,D2] of D.values()){(H.get(C)??H.set(C,[]).get(C)).push(M);(I.get(C+"|"+D2)??I.set(C+"|"+D2,[]).get(C+"|"+D2)).push(M);}
 const pairs=M=>[...M.values()].reduce((c,L)=>c+L.length*(L.length-1)/2,0);
 return [p,D.size,H.size,I.size,pairs(H),pairs(I),[...I.values()].filter(L=>L.length>1).slice(0,3)];
}

function three(p,M){
 const R=new Uint8Array(p);for(let i=1;i<p;i++)R[i*i%p]=1;
 const ar=(a,b)=>R[(b-a+p)%p],rot=x=>((x<<1)&7)|(x>>2);
 const O=[];for(let v=0;v<p;v++)if(!M.includes(v))O.push([v,M.reduce((t,m,i)=>t|(ar(m,v)<<i),0)]);
 const P=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],D=new Map();
 for(let x=0;x<O.length;x++)for(let y=x+1;y<O.length;y++)for(let z=y+1;z<O.length;z++){
  const L=[O[x],O[y],O[z]];let key=1e6;
  for(const p of P){
   const [a,b,c]=p.map(j=>L[j]);const t=ar(a[0],b[0])+2*ar(a[0],c[0])+4*ar(b[0],c[0]);
   let A=a[1],B=b[1],C=c[1];for(let k=0;k<3;k++){key=Math.min(key,t+8*(A+8*B+64*C));A=rot(A);B=rot(B);C=rot(C);}
  }
  D.set(key,(D.get(key)??0)+1);
 }
 return D;
}
function inspect(code){
 const A=Array.from({length:6},()=>Array(6).fill(0));
 for(let i=0;i<3;i++){const j=(i+1)%3;A[i][j]=1;}
 for(let i=0;i<3;i++){const s=(code>>(3+3*i))&7;for(let j=0;j<3;j++){A[j][i+3]=(s>>j)&1;A[i+3][j]=1-A[j][i+3];}}
 for(const [b,i,j] of [[0,3,4],[1,3,5],[2,4,5]]){A[i][j]=(code>>b)&1;A[j][i]=1-A[i][j];}
 const K=A.map((row,i)=>row.map((x,j)=>!!x||i===j));
 for(let z=0;z<6;z++)for(let i=0;i<6;i++)for(let j=0;j<6;j++)K[i][j]||=K[i][z]&&K[z][j];
 const prime=Array.from({length:62},(_,i)=>i+1).every(m=>{
  const S=Array.from({length:6},(_,i)=>i).filter(i=>m>>i&1);
  return S.length<2||A.some((row,i)=>!(m>>i&1)&&S.some(j=>row[j]!==row[S[0]]));
 });
 return [prime,K.every(a=>a.every(Boolean)),A.map(a=>a.reduce((s,x,i)=>s+(x<<i),0))];
}
console.log(JSON.stringify([7,11,19,23,31,43,47,59].map(test)));
const S=[0,1,8],T=[0,1,18];
if(JSON.stringify(attachments(59,S))!==JSON.stringify(attachments(59,T)))
 throw Error("attachment decks");
const A=three(59,S),B=three(59,T);
console.log([A.get(10),B.get(10),inspect(10)]);
if(A.get(10)!==119||B.get(10)!==133||!inspect(10).slice(0,2).every(Boolean))
 throw Error("third attachment witness");
~~~
