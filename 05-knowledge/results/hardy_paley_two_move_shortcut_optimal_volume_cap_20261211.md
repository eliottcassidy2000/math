# An optimal 24-triangle cap for two primitive moves across six Paley cube bits

2026-12-11 · Hardy. The [six-bit shortcut](hardy_paley_characteristic7_minimal_trade_six_flip_shortcut_20261211.md) traversed trade volumes 6 then 42. **The optimal maximum of the two volumes is only 24.** In every odd extension of $\mathbb F_7$ of degree at least three a balanced version reaches 24 then 24. No two-move route changing six cube bits can use a smaller cap, even with an arbitrary intermediate tiling. This complements [Cauchy's general total-volume tradeoff](https://github.com/eliottcassidy2000/math/commit/9d9aeaaaeae3e505ebb26d7fbc3b506fe084addc), which gives 48 as the minimum total for two moves.

## A lower bound for any two-move route

Partition the tournament arcs into the old cube's blocks indexed by difference orbit and additive coset. Each endpoint triangle lies inside a single block; a *mixed* triangle covers arcs of more than one block. Let cube tilings $X,Z$ differ on $k\ge3$ blocks and suppose that $X\to Y\to Z$ consists of two primitive trades. A changed block cannot be covered entirely by internal triangles of $Y$. If it were, on at least one of the two moves any change in that block forms a component isolated from all other blocks. By primitivity that whole move would be confined to that one block. Then the other move would separately change at least $k-1$ blocks, with no mixed triangles anywhere because the intermediate differs from a cube endpoint only inside one block. This contradicts primitivity.

The arc count of every block is a multiple of three, as is the count covered by internal triangles of $Y$. So at least three mixed arcs are needed in each of the $k$ changed blocks. Each mixed triangle pays three arcs, hence $Y$ contains at least $k$ mixed triangles. For triangle sets of equal cardinality write $v(A,B)=|A\setminus B|$. The exact difference-set identity is
$$
v(X,Y)+v(Y,Z)-v(X,Z)
=|Y\setminus(X\cup Z)|+|(X\cap Z)\setminus Y|.
$$
The right side is at least the number of mixed triangles in $Y$. Since $v(X,Z)=pk$, the total volume is at least $(p+1)k$, and the larger move must replace at least $\lceil(p+1)k/2\rceil$ triangles. The argument does not require restricting intermediate triangles to the affected blocks. It does require two primitive moves and $k\ge3$.

## Balancing the six-block construction

Stay in characteristic seven, and keep the intermediate tiling $Y$ from the original six-triangle affine switch. In each of the six affected Fano blocks call the decomposition containing the old switch triangle the *vacancy side*. The intermediate contains six triangles of the vacancy side in each block, and six mixed triangles replacing the vacancies. Choose $X$ to use the vacancy side in three of the six blocks and the opposite side in the other three; let $Z$ reverse all six choices. Both agree with $Y$ off the affected blocks.

When comparing a cube endpoint with $Y$, in a vacancy-side block only the missing triangle appears on the endpoint side of the cancelled overlap, and its three arcs connect it to the mixed triangles. In an opposite-side block the seven endpoint triangles and six internal triangles of $Y$ form a Fano incidence graph minus one vertex, still connected; the mixed triangles attach through the three vacancy arcs. Either way, contracting the piece leaves the same six-triangle switch incidence as in the original proof. The overlap is connected, so each move is primitive. Each comparison removes one endpoint triangle on each of the three matching vacancy blocks and seven on each of the other three. Its volume is therefore $3+3\cdot7=24$, attaining the lower bound. All 20 choices of the three blocks work on every parameter of the original template.

## Equality requires pure blocks in characteristic seven

If a two-move route attains total $8k$ in characteristic seven, the lower-bound chain is exact: there are exactly $k$ mixed triangles, their arcs all lie in the changed blocks, each changed block supplies exactly three such arcs, and no triangle shared by the endpoints is removed. Inside a changed block every directed triangle is in one of its two Fano tilings: the regular seven-vertex tournament has $\binom73-7\binom32=14$ directed triangles, and the two sides already give 14 distinct ones. Of the six internal triangles used by $Y$, all six must come from the same side. Indeed if both sides were used, a single row forbids three columns, and two rows forbid five columns; the smaller used side has at most three triangles and the other side cannot fill out six. Thus every changed block leans wholly toward one endpoint, with one triangle missing. If $a$ of the blocks lean toward $X$ and $b=k-a$ toward $Z$, the volumes are $k+6b$ and $k+6a$. In particular $4k$ can cap both moves only when $k$ is even. This is a restriction on equality, not a construction for every $k$.

## Replay

In $\mathbb F_{343}$ it checks all $84\cdot20=1,680$ balanced choices of template parameters and endpoints, verifying the arc sets and the connected components of both 24-triangle overlaps.
~~~js
function field(){
 const p=7,e=3,q=p**e,mod=x=>(x%p+p)%p;
 const d=n=>Array.from({length:e},()=>{const x=n%p;n=Math.floor(n/p);return x;});
 const pack=w=>w.reduceRight((a,b)=>p*a+mod(b),0);
 return {q,add:(a,b)=>{const u=d(a),v=d(b);return pack(u.map((x,i)=>x+v[i]));},
  mul:(a,b)=>{const u=d(a),v=d(b),w=Array(e).fill(0);
   for(let i=0;i<e;i++)for(let j=0;j<e;j++)w[(i+j)%e]+=u[i]*v[j]*(i+j>=e?2:1);
   return pack(w);
  }};
}
const U=[[0,1,2],[0,4,3],[0,5,6],[1,3,7],[2,7,5],[4,6,7]],V=[[0,0],[1,0],[5,0],[3,5],[2,1],[4,3],[6,1],[0,1]],m=7;
const {q,add,mul}=field(), sub=(a,b)=>add(a,mul(6,b)), sq=new Set(Array.from({length:q-1},(_,i)=>mul(i+1,i+1)));
const successes=[];
for(let t=7;t<q;t++){
 const W=V.map(([a,b])=>add(a,mul(b,t)));
 if(new Set(W).size!==8)continue;
 const bank=new Map();let yes=true;
 for(let j=0;j<6;j++){let [a,b,c]=U[j].map(i=>W[i]);let x=sub(b,a);
  if(!sq.has(x)){yes=false;break;}
  const D=Math.min(x,mul(2,x),mul(4,x)),C=Math.min(...Array.from({length:7},(_,k)=>add(a,mul(x,k))));
  const bit=(m>>j)&1,K=D+","+C;
  if(bank.has(K)&&bank.get(K)!==bit){yes=false;break;}
  bank.set(K,bit);
 }
 if(yes)successes.push({t,W,bank:[...bank]});
}

const N=[[0,1,3],[0,5,2],[0,4,6],[1,2,7],[3,7,4],[5,6,7]];
const assert=(x,m)=>{if(!x)throw Error(m);};
const arcs=([a,b,c])=>[a*q+b,b*q+c,c*q+a];
function arcmap(A){
 const C=new Map();for(let i=0;i<A.length;i++)for(const a of arcs(A[i])){
  assert(!C.has(a),"duplicate");C.set(a,i);
 }return C;
}
function components(A,B){
 assert(A.length===B.length,"sizes");
 const I=arcmap(A),J=arcmap(B),n=A.length;
 const E=Array.from({length:2*n},()=>[]);
 assert(I.size===J.size,"edge set sizes");
 for(const [k,i] of I){assert(J.has(k),"arc mismatch");const j=n+J.get(k);E[i].push(j);E[j].push(i);}
 const seen=new Set(),Q=[];
 for(let i=0;i<E.length;i++)if(!seen.has(i)){
  const a=[i];seen.add(i);for(let k=0;k<a.length;k++)for(const j of E[a[k]])if(!seen.has(j)){a.push(j);seen.add(j);}Q.push(a.length/2);
 }
 return Q.sort((a,b)=>a-b);
}

let balanced=0;
const pop=x=>{let n=0;while(x){n+=x&1;x>>=1;}return n;};
for(const {W} of successes){
 const vac=[],opp=[],cuts=U.map(u=>u.map(i=>W[i])),splice=N.map(u=>u.map(i=>W[i]));
 for(let j=0;j<6;j++){
  const [a,b]=cuts[j],x=sub(b,a),r=(m>>j&1)?4:2;
  vac[j]=[];opp[j]=[];
  for(let k=0;k<7;k++){
   const u=add(a,mul(k,x)),v=add(u,x);
   vac[j].push([u,v,add(v,mul(r,x))]);opp[j].push([u,v,add(v,mul(6-r,x))]);
  }
 }
 const Y=vac.flatMap(a=>a.slice(1)).concat(splice);
 function noncommon(A,B){
  const code=u=>u.slice().sort((a,b)=>a-b).join();
  const K=new Set(B.map(code));return A.filter(u=>!K.has(code(u)));
 }
 for(let m=0;m<64;m++)if(pop(m)===3){
  const X=vac.flatMap((a,j)=>(m>>j&1)?opp[j]:a),Z=vac.flatMap((a,j)=>(m>>j&1)?a:opp[j]);
  assert(components(noncommon(X,Y),noncommon(Y,X)).join()==="24","first cap");
  assert(components(noncommon(Y,Z),noncommon(Z,Y)).join()==="24","second cap");
  balanced++;
 }
}
assert(balanced===1680,"balanced choices");
console.log({balanced,primitiveChecks:2*balanced});

~~~
