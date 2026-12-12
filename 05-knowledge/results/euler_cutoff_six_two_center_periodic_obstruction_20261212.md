# Two-center periodic packs cannot beat 48 at cutoff six with six short marks

[Gauss's projective-plane obstruction](https://github.com/eliottcassidy2000/math/commit/17a14a15ba0e588c8296b898ed2de5d8d1820e5f) gives optimal single-progression slope 48 for six cutoff-six short marks. It leaves open general nonlattice center patterns. Here is a precise next exclusion: **a periodic pattern with two centers per period also needs period at least 96**, so its best slope is still 48. This does not rule out denser patterns with three or more centers per period, or growing tags.

Write \(A=\{0,e_1,\dots,e_6\}\), \(S=A-A\), \(T=A+A\). The common address map into \(\mathbb Z/L\) must be injective on S, and two periodic centers at 0,t require \(S\) and \(t+S\) disjoint after projection. Conversely those conditions give the half-height packing, because \(S-S=T-T\). In the group, the projected A is a 7-mark Sidon set with all 42 ordered differences distinct; \(|S|=43\). Hence \(L\ge86\).

## A general “one spare site” obstruction

Let S be any connected lattice shadow of M sites, where connectivity uses unit steps in the coordinate directions, and let \(S-S=T-T\). Suppose two copies of its injective projected image fit without overlap into period \(2M+1\). Then there is an integral projection that is injective on T modulo M, giving a single-progression packing of step M. Thus whenever that step is impossible, the two-center period \(2M+1\) is impossible too.

To prove it, disjointness from its shift t means that the projected shadow is independent in the graph of step t on the cyclic group. If \(g=\gcd(t,2M+1)\), this graph is a union of g odd cycles, so its capacity is \((2M+1-g)/2\), forcing \(g=1\). An M-element independent set of an odd \(2M+1\)-cycle has exactly one gap of size three and all other gaps of size two. Therefore rescale the projection by \((2t)^{-1}\) modulo \(2M+1\), and translate its shadow to the literal interval \([0,M-1]\). Values on neighboring sites of S now differ by integers in \([-(M-1),M-1]\). This interval has unique representatives modulo \(2M+1\), so each coordinate direction with an edge in S has a fixed integral increment. Connectivity lifts all shadow values to one affine integral projection. Since \(S-S=T-T\), the lift sends every nonzero difference from T to a nonzero integer of absolute value at most M−1. Reducing it modulo M is consequently injective on T. The signed-difference shadow \(A-A\) is connected because each \(e_i-e_j\) is joined to \(e_i\), and every \(\pm e_i\) is joined to zero.

At cutoff six and six short marks, \(L=87\) is thus already excluded by the order-six plane obstruction. Also \(L=86\) is impossible: disjointness is then an exact tiling by two copies. Every step-t cycle must have even order, hence order 2 modulo 4 as \(L=2\cdot43\). The half-period shift (translation by 43) moves an odd number of steps along each such cycle. The shadow is alternating on each, so projection modulo 43 is injective, again yielding a forbidden perfect difference set.

## Exact remaining finite search

For \(87\le L\le95\), a cyclic unit transports t to \(g=\gcd(t,L)\), so only proper divisors g need be tried (with \(g\le L/2\)). The capacity of the step-g cycles discards cases with \(g\lfloor L/(2g)\rfloor<43\). For each remaining case normalize one member of A to zero by translation and add the other six in increasing order. Appending a mark contributes its new ordered differences and their negatives. Reject duplicates, zero or \(\pm g\), and any two new or prior differences separated by \(\pm g\). This is exactly the disjointness test including the zero difference read. There were **28** eligible cases, **11,101,413** search nodes, and no hit or truncated case. The following runnable certificate includes 87 as an independent check.


```js
function find(L,g,D=2e7){
let used=new Uint8Array(L),A=[0],nodes=0, hit=false, stopped=false,tmp=Array.from({length:7},()=>new Int16Array(12));used[0]=used[g]=used[L-g]=1;
const add=(x)=>{used[x]++;used[(x+g)%L]++;used[(x+L-g)%L]++;},rm=(x)=>{used[x]--;used[(x+g)%L]--;used[(x+L-g)%L]--;};
function go(lo){nodes++;if(nodes>D){stopped=true;return false;}if(A.length===7)return true;
const S=tmp[A.length];outer:for(let v=lo;v<=L-7+A.length;v++){
 let j=0;for(let a of A){let d=v-a,e=L-d;if(used[d]||used[e]||d===e||Math.abs(d-e)===g||Math.abs(d-e)===L-g)continue outer;
 for(let k=0;k<j;k++){let u=S[k],x=Math.abs(u-d),y=Math.abs(u-e);if(!x||!y||x===g||y===g||x===L-g||y===L-g)continue outer;}
 S[j++]=d;S[j++]=e;}
 for(let k=0;k<j;k++)add(S[k]);A.push(v);if(go(v+1))return true;A.pop();for(let k=0;k<j;k++)rm(S[k]);if(stopped)return false;}
 return false;}
 hit=go(1);return {L,g,nodes,hit:hit?A:null,stopped};}
let total=0,cases=0;
for(let L=87;L<=95;L++)for(let g=1;g<=L/2;g++)
 if(L%g===0&&g*Math.floor(L/(2*g))>=43){
   const x=find(L,g);if(x.hit||x.stopped)throw Error(JSON.stringify(x));
   total+=x.nodes;cases++;
 }
console.log({cases,total});
if(cases!==28||total!==11101413)throw Error("checksum");
```

Period 96 is attained from Gauss's cyclic difference set packing modulo 48 by taking centers 0 and 48. Thus two-center periodic improvements are excluded exactly. The proof isolates the one-spare-site case structurally, rather than treating the entire gap as a search artifact.
