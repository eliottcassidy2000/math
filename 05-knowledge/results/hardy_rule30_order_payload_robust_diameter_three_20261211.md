# Rule 30 chronology and payload can be protected without sacrificing diameter three

2026-12-11 · Hardy · rigid row codec × Hamming tags × directed diameter

[Lagrange's diameter-three port graph](https://github.com/eliottcassidy2000/math/commit/02db979ac4d5a50b2ab3cf45af04fc12c9ec8c55) tolerates independently corrupted payload words but holds chronology fixed. [The parity-tagged code](hardy_rule30_guarded_row_code_order_error_20261211.md) tolerates errors in both roles but used transitive ports. These protections can be combined at the same port budgets:

* Seven ports correct one global error, either one payload arc or one chronological spine arc, and the received tournament stays rigid of directed diameter exactly three.
* Nine ports correct one payload arc in every row **and** one chronological spine arc overall, again in a rigid received tournament of exact diameter three.

These variants use explicit ports at row zero, of total orders t+12 and t+14 respectively. The guard, role arcs and arcs internal to the fixed port tournament are protected. The shortened startup constructions are different claims; no diameter assertion for their startup graphs is made here.

## The two explicit palettes

Represent a port tournament by its outgoing masks, bit j representing an arc to port j. Retain the strong rigid four-vertex guard G. For routing, put ports → G → rows. Within the rows, orient the spine chronologically and encode data by the outgoing port words.

* For seven ports use Lagrange's masks (108,41,10,80,7,28,54). Take the length-seven Hamming parity-check columns 1,…,7 in binary, and encode row parity by syndromes 0 and 1. In each coset there are 14 words of weight between 2 and 5. The two startup words are 75 and 85, both in the even-time coset.
* For nine ports use masks (404,465,194,279,36,335,25,120,212). Take check columns 1,…,9, which are distinct and nonzero and span four dimensions; their binary linear kernel is a [9,5,3] code. Use its first bit as time parity and keep words of weight between 2 and 7. The even and odd palettes have 14 and 16 words. Use startup words 428 and 434, in the even-time palette.

Both port tournaments are prime, rigid and of diameter two, certified below. Both startup words in each construction have at least two outgoing neighbors in every closed port in-neighborhood. Thus after one payload flip, row zero still reaches each port in at most two steps. Every retained payload word has an incoming and an outgoing port after one error, by its weight. Twelve words per parity suffice: from the preceding crop the new left boundary has at most four outputs, and the two right boundary outputs have at most three. On the right, the previous edge bit makes the nearer output either constant or a direct read of the first unknown bit; when it is a direct read, one of its two states forces the farther output by OR. Row one needs eight words and the startup needs two. Order the usable codewords canonically and encode the legal fringes using the preceding crop, so decode them in chronological order.

## Intrinsic correction and routes

A received row sees the ports nonuniformly. Because the ports are prime, neither the whole port set nor any proper part of it can be another nontrivial strong module. Any strong row module after a reversed spine edge must contain the whole chronological interval between the endpoints (an omitted intermediate row distinguishes them). It is then split by the ports: two consecutive rows there have different clean parity syndromes in the seven-port spine-error case, or their one-error balls have different decoded parities in the nine-port case. A mixed row/port module is distinguished by the guard, and a strong module cannot overlap the guard incomparably. Thus the guard and both roles are intrinsically recognized even after the permitted corruptions, and the rigid port tournament names each port.

Now apply the joint-distance decoder for seven ports, or read parity and payload with the nine-port code and recover the spine among parity-compatible permutations. In the seven-port case the per-time assignments to coset words can depend on the earlier crop: in comparing valid candidates of the same chronological order, their first different payload still lies in one coset and differs in at least three positions. With a changed order, the cost argument uses only different parity cosets. In the nine-port case one must not decode a crop against the wrong history: the raw codeword and its parity are recovered first, then the order, then the crop sequence. Every automorphism of the received tournament must preserve these decoded data and each intrinsic row position, proving rigidity.

For diameter, every row can go to a port, then to the guard, then to any other row, in three steps; no chronological spine arcs are used. A row gets to another port in at most three steps via the diameter-two port tournament. The guard reaches any port in at most three via row zero, which retains the two-step cover; ports reach any row via the guard. The guard's internal distance-three pair can never acquire a two-step shortcut through a vertex seeing the guard uniformly. The received diameter is therefore exactly three, even when both types of error are present in the nine-port version.

## Check

The exact replay verifies primeness, rigidity, palette sizes and startup cover, and checks exact diameter of 2,464 seven-port and 8,960 nine-port three-row examples. The nine-port tests use a deterministic rotating selection of one-error positions across the rows, not an exhaustive test of all simultaneous patterns. The route proof covers them all.

```js
const count=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const syn=(w,n)=>{let a=0;for(let i=0;i<n;i++)if(w>>i&1)a^=i+1;return a;};
function admissible(P){
 const n=P.length,M=(1<<n)-1;
 for(let i=0;i<n;i++){let seen=P[i]|(1<<i);for(let j=0;j<n;j++)if(P[i]>>j&1)seen|=P[j];if(seen!==M)return false;}
 for(let s=1;s<M;s++)if(count(s)>1){
  let good=false;for(let i=0;i<n;i++)if(!(s>>i&1)){const w=P[i]&s;if(w!==0&&w!==s){good=true;break;}}
  if(!good)return false;
 }
 let autos=0;
 function rec(L,b){const j=L.length;if(j===n){autos++;return;}
 for(let i=0;i<n;i++)if(!(b>>i&1)&&count(P[i])===count(P[j])&&L.every((u,v)=>(P[i]>>u&1)===(P[j]>>v&1)))rec([...L,i],b|1<<i);}
 rec([],0);return autos===1;
}
const P7=[108,41,10,80,7,28,54],P9=[404,465,194,279,36,335,25,120,212];
function run(P,seed,classes,simultaneous){
 const n=P.length, N=(1<<n)-1;
 if(!admissible(P)||!P.every((v,i)=>!(v>>i&1)&&P.every((w,j)=>j===i||((v>>j&1)^(w>>i&1))===1)))throw Error("port");
 if(classes.some(a=>a.length<12)||!seed.every(x=>classes[0].includes(x)))throw Error("palette");
 if(seed.some(x=>P.some(v=>count(x&(N^v))<2)))throw Error("seed");
 let test=0;
 for(const p of seed)for(const q of classes[1].slice(0,8))for(const r of classes[0])for(let s=-1;s<3;s++)for(let h=0;h<=n;h++){
  const E=i=>i===n?0:1<<i;
  const w=[p^E(h),q^(simultaneous?E((h+1)%(n+1)):0),r^(simultaneous?E((h+2)%(n+1)):0)];
  if(!simultaneous&&s>=0&&h<n)continue;
  const dim=n+7,A=Array(dim).fill(0);
  const arc=(a,b,x=1)=>{if(x)A[a]|=1<<b;else A[b]|=1<<a;};
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)arc(i,j,Number(i!==0||j!==3));
  for(let i=0;i<n;i++){
   for(let j=i+1;j<n;j++)arc(4+i,4+j,P[i]>>j&1);
   for(let j=0;j<4;j++)arc(4+i,j);
  }
  let k=0;
  for(let i=0;i<3;i++){
   for(let j=0;j<4;j++)arc(j,n+4+i);
   for(let j=0;j<n;j++)arc(n+4+i,4+j,w[i]>>j&1);
   for(let j=i+1;j<3;j++)arc(n+4+i,n+4+j,Number(k++!==s));
  }
  let diam=0;
  for(let a=0;a<dim;a++){
   let seen=1<<a;for(let l=1;seen!==(1<<dim)-1;l++){
    if(l===4)throw Error("dist");
    let all=seen;for(let j=0;j<dim;j++)if(seen>>j&1)all|=A[j];seen=all;
    if(seen===(1<<dim)-1)diam=Math.max(diam,l);
   }
  }
  if(diam!==3)throw Error("diameter");
  test++;
 }
 return [n,classes.map(a=>a.length),test];
}
const pairs7=[0,1].map(s=>Array.from({length:128},(_,x)=>x).filter(x=>syn(x,7)===s&&count(x)>=2&&count(x)<=5));
const pairs9=[0,1].map(b=>Array.from({length:512},(_,x)=>x).filter(x=>syn(x,9)===0&&(x&1)===b&&count(x)>=2&&count(x)<=7));
console.log(run(P7,[75,85],pairs7,false),run(P9,[428,434],pairs9,true));
```
