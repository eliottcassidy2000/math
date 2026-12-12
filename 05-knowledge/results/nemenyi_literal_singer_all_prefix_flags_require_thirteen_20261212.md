# Retaining the literal Singer octad takes at least 13 charts for every prefix flag

For the fixed eight binary bivectors in [Shannon's Singer bank](shannon_binary_pfaffian_eight_chart_singer_cycle_20261212.md), a shared bank for the two-, four-, six-, and eight-spoke pure prefix reads requires **at least thirteen charts for every nested flag**. This improves the all-flags lower bound 12 in [Euler's octad analysis](euler_pfaffian_singer_octad_rank_metric_prefix_extension_20261212.md) and removes the standard-coordinate restriction from his thirteen-chart obstruction. This is a retaining-bank result only; it does not increase the lower bound for arbitrary replacement banks. It is also consistent with the [twelve-chart six/eight witness](https://github.com/eliottcassidy2000/math/commit/77124d0237b89d47907771d27f57dbf5a29ebe57), which does not give both shorter reads.

## Four added charts force a special pair

Work in even exterior words. Let W be the span of the original octad, and T the three-dimensional target span of the proper nested prefix volumes U₂,U₄,U₆. Euler's folded rank description gives W∩T=0 and shows that any Gaussian chart inside W+T contributes at most the U₂ direction modulo W.

If four added words suffice, their images modulo W must span T and hence their images modulo W+T span at most one dimension. All words outside W+T then occupy the same nonzero coset. Differences between pairs of outside words are in W+T; together with the inside words these must span T modulo W. In particular the differences must span the two-dimensional plane of directions U₄,U₆ after quotienting by U₂. Fix one outside word as a reference. The projected differences to it, including zero, must contain at least three distinct points of F₂²; any such set has all three nonzero differences. Thus some two new charts have even-word sum

    J + u + U₆,

where J is in the even subset span of the original octad and u is either zero or the simple two-volume U₂. A top term can be absorbed in J because the octad contains the top read. This follows only from dimension and the binary coefficient field.

## Exact all-flags obstruction

We show the stronger statement: if two Gaussian words differ by an old even sum J and a zero or simple quadratic u, with the quartic of the combined difference zero, **its sextic is zero too**. This does not need the sextic to be decomposable or nested with u.

Write c=J₂ and d=c+u. The two bivectors are x and x+d. The quartic condition is the linear equation

    x∧d = J₄ + d^[2].

For every candidate c,u the replay first checks a necessary screen. Since u is simple or zero, u^[2]=0 and u²=0. Multiplying the right side by d, using d²=0, gives exactly (J₄+c^[2])∧d. Test this by a precomputed four-chunk linear map. Then solve the full quartic equation over F₂.

**One solution is enough.** If x' is another solution, write y=x'+x. Then y∧d=0 and the change in the pair word is E(x)(1+E(y))(1+E(d)). This vanishes. To see it in eight dimensions, choose Darboux coordinates for d. If d has rank at least six, testing a full Darboux pair disjoint from a proposed cross term kills every cross coefficient of y, and testing two full pairs forces the within-pair coefficients to agree. Then y=0 or d. If d has rank four, all coefficients of y using a coordinate outside the four-dimensional support vanish by the same unused-pair test; the product (1+E(y))(1+E(d)) has zero quartic and all higher terms vanish on that support. If d has rank two, every term of y meets its two-dimensional support, so multiplying any positive divided power of y by d gives zero. The zero case is immediate.

There are 64 distinct quadratic parts of old even sums. Each has two representatives, differing by the pure top word; either gives the same quartic and sextic. There are 10,796 possibilities for u, including zero. Of their 690,944 combinations, 86,494 survive the wedge screen and 86,388 with d nonzero satisfy the full quartic solve. None gives a nonzero sextic. The omitted d=0 case has c=u=0 (the octad has no rank-two quadratic); the combined difference is then zero through grade six. This contradiction proves the all-flags claim.


## A literal fourteen-chart extension

The same retaining problem has a **14-chart upper bound**, with a flag that need not be the standard one. Start with [Kaczynski's literal twelve-chart six/eight bank](https://github.com/eliottcassidy2000/math/commit/77124d0237b89d47907771d27f57dbf5a29ebe57) whose six-volume has monomial masks 235 and 237. Append the chart with bivector u = e₁∧(e₂+e₃) and the u-translate of his second added chart. The zero chart and the u chart give u; the unshifted and shifted pair, plus those two, give the pure four-volume with monomial masks 163 and 165. The earlier six/eight selectors are untouched. In the nested basis with vector masks [1,6,32,128,8,64,2,16], these are precisely the required prefixes.

The six new literal columns are in the replay below. Every old physical chart is retained, not merely its even word. A common mark e₁ is kept. This leaves a **13–14 bracket** for the retaining problem allowing a choice of flag, separate from the arbitrary-bank shared bracket. 

## Replay (Node.js)

```js
const A=[0,34632516,1233944,8548444,33686360,9488192,41989916,43164676];
const N=8,W=1<<N,B=x=>1n<<BigInt(x), E=[];
const pc=n=>{let h=0;while(n){n&=n-1;h++;}return h;},deg=Array.from({length:W},(_,i)=>pc(i));
for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)E.push((1<<i)|(1<<j));
function exp(x){
 const rows=Array(N).fill(0);for(let i=0;i<E.length;i++)if(x>>i&1){let e=E[i],u=e&-e,v=e^u;rows[31-Math.clz32(u)]|=v;rows[31-Math.clz32(v)]|=u;}
 const z=new Uint8Array(W);z[0]=1;let h=1n;
 for(let m=1;m<W;m++)if(!(deg[m]&1)){const u=m&-m,r=m^u;for(let v=r&rows[31-Math.clz32(u)];v;v&=v-1)z[m]^=z[r^(v&-v)];if(z[m])h|=B(m);}
 return h;
}
function grade(w,d){let x=0n;for(let a=0;a<W;a++)if(deg[a]===d)x|=w&B(a);return x;}
const W0=A.map(exp),v8=B(255);
if(W0.reduce((a,b)=>a^b,0n)!==v8)throw Error("singer");
function wedgeLocal(c,i){let z=0n;for(let j=0;j<E.length;j++)if((c>>j&1)&&!(E[i]&E[j]))z^=B(E[i]|E[j]);return z;}
function sol(c,Y){
 const L=new Map(),K=[];
 for(let i=0;i<E.length;i++){let x=wedgeLocal(c,i),s=1<<i;while(x){const b=x.toString(2).length;if(!L.has(b)){L.set(b,[x,s]);break;}const [v,t]=L.get(b);x^=v;s^=t;}if(!x)K.push(s);}
 let v=0;while(Y){const z=L.get(Y.toString(2).length);if(!z)return null;Y^=z[0];v^=z[1];}
 return {v,K};
}

function wedge2(a,b){let v=0;for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(((a>>i&1)&(b>>j&1))^((a>>j&1)&(b>>i&1)))v|=1<<E.indexOf((1<<i)|(1<<j));return v;}
const U=new Map([[0,[0,0]]]);
for(let x=1;x<256;x++)for(let y=x+1;y<256;y++){const d=wedge2(x,y);if(!U.has(d))U.set(d,[x,y]);}
const as=(x,d)=>Array.from({length:256},(_,i)=>i).filter(i=>deg[i]===d&&(x&B(i)));
function wedgeZ(A,D){let z=0n;for(const a of A)for(const d of D)if(!(a&d))z^=B(a|d);return z;}
function supp(z,k){
 const R=new Uint8Array(256),basis=new Uint8Array(8);let n=0;
 for(const m of as(z,k))for(let t=m;t;t&=t-1){let b=t&-t;R[m^b]^=b;}
 const has=x=>{while(x&&basis[31-Math.clz32(x)])x^=basis[31-Math.clz32(x)];return !x;};
 for(let x of R)while(x){let b=31-Math.clz32(x);if(basis[b])x^=basis[b];else{basis[b]=x;n++;break;}}
 return {n,has};
}
function span(x){
 const T=Array.from({length:4},()=>Array(128).fill(0n));
 for(let j=0;j<4;j++)for(let u=1;u<128;u++){const a=u&-u;T[j][u]=T[j][u^a]^x[7*j+31-Math.clz32(a)];}
 return u=>T[0][u&127]^T[1][(u>>7)&127]^T[2][(u>>14)&127]^T[3][u>>21];
}
const seen=new Set, counts=[0,0,0,0,0], hit=[];
for(let m=0;m<256;m++)if(pc(m)%2===0){
 const c=A.reduce((a,b,i)=>m>>i&1?a^b:a,0);if(seen.has(c))continue;seen.add(c);
 const J=W0.reduce((a,b,i)=>m>>i&1?a^b:a,0n),J4=grade(J,4),J6=grade(J,6);
 const Q=as(J4^grade(exp(c),4),4);
 const f=span(E.map(a=>wedgeZ([a],Q)));
 for(const [u,[e1,e2]] of U){
  counts[0]++;const d=c^u;if(f(d))continue;counts[1]++;
  if(!d){if(J4||!J6)continue;throw Error('zero case');}
  const dW=exp(d),L=sol(d,J4^grade(dW,4));if(!L)continue;counts[2]++;
  const x=L.v,V=J^exp(x)^exp(x^d),Z=grade(V,6);if(grade(V,4))throw Error('solve');
  if(!Z)continue;counts[3]++;
  const S=supp(Z,6);if(S.n!==6||(u&&(!S.has(e1)||!S.has(e2))))continue;
  counts[4]++;hit.push({m,c,u,x,d,Z:String(Z)});
 }
}
if(seen.size!==64||U.size!==10796||String(counts)!=='690944,86494,86388,0,0')throw Error(JSON.stringify({counts,hit}));
console.log({classes:seen.size, U:U.size, counts});

const literal=[[1,0,0,0,0,0,0,0],[137,58,162,200,36,224,32,60],[107,53,148,54,39,146,99,43],[243,189,60,190,167,58,227,179],[77,179,171,176,41,173,109,13],[129,174,184,194,202,254,142,238],[177,63,135,60,172,193,168,241],[9,186,108,10,84,46,16,190],[137,186,162,200,36,224,32,188],[167,15,135,39,9,0,0,0],[7,193,128,71,0,0,0,0],[230,40,96,46,129,0,0,0],[14,168,136,40,7,0,0,0],[7,6,0,0,0,0,0,0]];
const flag=[1,6,32,128,8,64,2,16];
function physical(L){
 let w=1n;for(const v of L){let z=w;for(let i=0;i<256;i++)if(w&B(i))
  for(let a=v&~i;a;a&=a-1)z^=B(i|(a&-a));w=z;}
 return w;
}
const goal=[[0,13],[0,9,12,13],[0,1,8,9,10,11],[0,1,2,3,4,5,6,7]];
for(let i=0;i<4;i++){
 const p=goal[i].reduce((a,j)=>a^physical(literal[j]),0n),q=physical(flag.slice(0,2*i+2));
 if(p!==grade(q,2*i+2))throw Error('literal physical prefix '+i);
}
console.log({literal:literal.length,selectors:goal,flag});

```
