# Two reflections force a residue clock; four triples bypass it

**PROVED.** Exact classification of ordered two-edge integer reflection prefixes with consecutive private output sockets, including unequal sizes. Two odd sizes always fail this prefix. Nevertheless, a four-edge prefix gives a zero-slack chart for every odd loose cycle of triples of length at least five. Two or three loose triangles of triples also pack jointly without slack, though one does not have such an integer chart. These are all-order constructions for particular classes in Erdős #19, not a claim about the remaining orders of general EFL.

## 1. The exact two-edge compiler

Take edge sizes a,b≥3 and P=a+b−1 sites 0,…,P−1. Edge A contains private socket P−2, edge B contains private socket P−1. Require their union to fill the interval, one shared point t, and distinct integer reflection constants c_A,c_B (reflection i→c−i). Every chart is unique once its gap D=c_B−c_A is specified. The admissible gaps are exactly the integers satisfying:

    2 ≤ D ≤ a,  bD even,  t=bD/2−1 ∈ [1,P−3],
    if b even: D does not divide P, or bD ≤ P;
    if b odd:  D divides P, and P ≤ (b−1)D.

The constants are c_A=P−2 and c_B=P−2+D. To build both sets, put u=P+D−2−t and let A's membership x_i be

    x_i = [i mod D ≠ D−1]
          + [i≥t and i≡t (mod D)]
          − [i≥u and i≡u (mod D)].

B contains every point of the complement of A and also t.

**Proof of necessity and completeness.** Socket requirements give c_A≥P−2 and c_B≥P−1. Some edge contains 0, so one constant is at most P−1. If c_A=P−1<c_B, that edge must contain 0 and would then contain the forbidden socket P−1. If c_B=P−1<c_A, B pairs 1 with the forbidden socket P−2, so 1 must be in A. But A would pair 1 to an out-of-range point or to the forbidden P−1. Hence c_A=P−2, and B is supported on [D−1,P−1], giving D≤a. Summing all labels in both reflected sets, each sum is size times half the reflection constant; their union contributes P(P−1)/2 and their intersection t gives exactly t=bD/2−1. If D=1, the two sockets force 0 into both edges, contrary to this sum formula for b≥3.

Write y_i=1−x_i+[i=t]. Below D−1 only A is possible; at D−1, B must contain the partner of P−1 and hence x_(D−1)=0 (t≥D). The composition of the two reflections translates by D. For 0≤i≤P−1−D it gives y_(i+D)=y_(P−2−i), so x_(i+D)=x_i+[i+D=t]−[P−2−i=t]. This proves the displayed formula and leaves no free choices.

For even b the upward step lies on the initially zero lane D−1. The downward step is on lane P−1 mod D. If they are distinct both changes are legal; if the lanes coincide, the up-step must precede the down-step (t=u leaves x_t=0), equivalent to bD≤P. For odd b, D is even and the upward step is on the initially one lane D/2−1. The downward step must be on that same lane, and at or before t. This gives precisely D|P and P≤(b−1)D.

In these permitted cases x is binary, x_t=1, x_(P−1)=0 and x_(P−2)=1. For even b, the low reflection i→P−2−i either interchanges the two changing lanes, or reverses the single nonzero interval from t through u−D; on all other lanes it preserves x. For odd b it fixes the changing lane and reverses its zero interval from u through t−D (empty when u=t); the untouched zero lane D−1 is fixed. Thus A is reflected. The translation identity then gives B's reflection throughout [D−1,P−1]. Finally the actual sizes a',b' sum to P+1, and the label-sum identity for them gives t=b'D/2−1, hence b'=b and a'=a. This proves sufficiency too.

In particular two odd input sizes cannot work: c_A=P−2 would be odd and an odd reflected set needs an integer fixed point. For a=b=s even, D=2 always works, and D=3 works exactly for s≥6 with s not congruent to 2 mod 3. No larger gap is possible from t≤P−3. The mixed sizes (a,b)=(6,3) admit the gap 4; (3,6) admit none, and (5,6) admit none in either order. Thus bridge size, socket order, and the two lane loads are separate constraints.

Start the two step-two lanes at P−2 and P−1, let each advance by 2δ, and close with a contiguous q-edge, q≥3, from the lower socket. This fills exactly L=P+2δ+q−2 sites. Adjacent lane gaps are twice the sum of the two step lengths measured in lane units; the largest possible is 2δ within a lane. The first edges of size e have gaps P−2+2(e−1) and P+2(e−1)−D from their left constants. Final gaps are 2(e−1)+q−1−2ε for socket parity ε=0,1. With empty lanes the closing gaps are L−1 and L−1−D. All are positive and less than L, as is D. This extends the balanced mixed-size application of the published [equal-size even prefix](kaczynski_efl_even_uniform_loose_cycles_odd_length_reflected_prefix_20261212.md), independently of the [unequal-load hole filling](kaczynski_efl_variable_load_padding_split_reflection_charts_20261212.md).

## 2. Triple cycles and a genuinely interlaced three-component repair

A four-triple left path, from the lower socket to the higher, reads

    5 6 7 | 1 3 5 | 0 1 2 | 0 4 8      constants 12,6,2,8.

It fills 0,…,8 with private sockets 7,8. For an odd length k=2h+5, attach h triples per lane, using {r+4i,r+4i+2,r+4i+4} from r=7,8, and close with {7+4h,8+4h,9+4h}. This fills 2k sites. No nonadjacent cycle edges intersect. Internal prefix gaps are 6,4,6. If h=0 the closing gaps are 4,8, below 10. If h>0 the entrance gaps are 6,12, the interior gaps 8, and the exit gaps 6,4, all below 2k≥14. This is the same two-lane convention as the odd-uniform constructions, but it works without padding for triples of every odd length ≥5.

An exhaustive six-site check gives no integer-reflected loose triangle of triples. However the following interlaced charts have no holes (semicolons separate components):

    two on 0..11:
      1 2 3 | 0 3 6 | 2 4 6 ; 5 7 9 | 5 8 11 | 9 10 11

    three on 0..17:
      1 2 3 | 0 3 6 | 2 4 6 ; 5 7 9 | 7 10 13 | 9 13 17 ;
      8 11 14 | 8 12 16 | 14 15 16

Their component color diameters are (4,6) and (4,12,8), respectively. Each edge is a three-term progression, all component pairs meet at their prescribed distinct contacts, and distinct components use disjoint labels. Every count of loose triangles other than a single one is a sum of 2s and 3s. In particular the three-component chart handles the deficit left by pairing one-hole charts in this uniformity. The singleton six-site failure is only for local **integer** reflection; modulo six the cyclic intervals [0,1,2], [2,3,4], [4,5,0] already work.

Translate any of the disjoint charts into the ambient label interval (with the even-length balanced charts where needed). Color a reflected large edge by its reflection constant modulo n, and each ordinary pair by its endpoint sum modulo n. Color gaps less than L≤n prevent collisions at intersecting large edges. At a vertex of a reflected large edge, a candidate pair of the same color would have to use its unique reflected partner, which is already in the large edge; linearity forbids that pair. A reflected fixed point has no such ordinary pair. Distinct ordinary pairs incident at a vertex have distinct endpoint sums.

## Archive transfer and boundary

The [September arithmetic braids](arithmetic_braids_20260917_geometry.md) make the useful distinction between two reflections and the translation they generate. The literal transfer here is the translation clock on the label interval: omitting either the selected shared point or the output sockets loses the jump positions and does not classify the charts. That archive's linked [Krieger, §6, Proposition 6.2](https://arxiv.org/pdf/1203.2555#page=23) uses the reciprocal of a nonvanishing iterate off excluded parameter components and reduces its maximum to the boundary. That result does not transfer to coloring; the boundary data here are an elementary forced initial strip. In the [published asymptotic EFL proof, §§2.3 and 8](https://pure-oai.bham.ac.uk/ws/files/185312739/EFL_arxiv20230125.pdf#page=28), the small-edge coloring reuses some large-edge colors via pseudorandom matchings and a reservoir. The exact reflection partner supplies a different, local substitute for that conflict control in this restricted class. The prefix and cluster constructions do not identify a tournament metagraph operator, and do not redefine the archived f/g operations.

## Exact replay

All ordered sizes 3 through 13 were exhaustively checked: 121 ordered pairs and 110 accepted prefix charts. Independently the formula rebuilt every such witness; 49 odd triple cycle charts through length 101 and both interlaced cluster charts were checked.

```js
function edges(L,s){
 let a=[];for(let c=0;c<=2*(L-1);c++){
  if(s%2&&c%2)continue;
  const pairs=[];for(let i=0;i<L;i++){let j=c-i;if(j>i&&j<L)pairs.push((1n<<BigInt(i))|(1n<<BigInt(j)));}
  const gen=(i,k,d)=>{if(k===0){a.push([d,c]);return;}for(let j=i;j<=pairs.length-k;j++)gen(j+1,k-1,d|pairs[j]);};
  gen(0,s>>1,s%2?1n<<BigInt(c/2):0n);
 }return a;
}
function theory(a,b){
 const P=a+b-1,ans=[];
 for(let D=2;D<=a;D++){
  if(b*D%2)continue;
  const t=b*D/2-1;
  if(t<1||t>P-3)continue;
  if(b%2===0?(P%D!==0||b*D<=P):(P%D===0&&P<=(b-1)*D))
   ans.push([P-2,P-2+D,t]);
 }
 return ans;
}
function rec(a,b,D,t){
 const P=a+b-1,u=P+D-2-t;
 const hit=(i,j)=>i>=j&&(i-j)%D===0;
 const vals=Array.from({length:P},(_,i)=>Number(i%D!==D-1)+Number(hit(i,t))-Number(hit(i,u)));
 return [vals.flatMap((v,i)=>v?[i]:[]),vals.flatMap((v,i)=>!v||i===t?[i]:[])];
}
const col=A=>A[0]+A.at(-1), inter=(A,B)=>A.filter(x=>B.includes(x));
function checkCycle(E,L){
 for(let i=0;i<E.length;i++){
  const A=E[i];if(A.some(x=>!A.includes(col(A)-x)))throw Error("reflection");
  for(let j=i+1;j<E.length;j++){
   const adj=j-i===1||j-i===E.length-1,g=Math.abs(col(A)-col(E[j]));
   if(inter(A,E[j]).length!==Number(adj)||adj&&(!g||g>=L))throw Error("seam");
  }
  const [left,right]=[E[(i+E.length-1)%E.length],E[(i+1)%E.length]];
  if(inter(A,left)[0]===inter(A,right)[0])throw Error("triple contact");
 }
}
function checkPack(G,L){
 const seen=new Set();
 for(const E of G){checkCycle(E,L);for(const x of new Set(E.flat())){if(seen.has(x)||x<0||x>=L)throw Error("label");seen.add(x);}}
 if(seen.size!==L)throw Error("hole");
}
const pair=[[[1,2,3],[0,3,6],[2,4,6]],[[5,7,9],[5,8,11],[9,10,11]]];
const triple=[pair[0],[[5,7,9],[7,10,13],[9,13,17]],[[8,11,14],[8,12,16],[14,15,16]]];
checkPack(pair,12);checkPack(triple,18);
let tripleCycle=0;const six=edges(6,3);
const one=x=>x>0n&&!(x&(x-1n));
for(let i=0;i<six.length;i++)for(let j=i+1;j<six.length;j++)for(let k=j+1;k<six.length;k++){
 const [a,x]=six[i],[b,y]=six[j],[c,z]=six[k];
 if(x!==y&&x!==z&&y!==z&&one(a&b)&&one(a&c)&&one(b&c)&&!(a&b&c))tripleCycle++;
}
if(tripleCycle)throw Error("single triangle fits");
for(let k=5;k<=101;k+=2){
 const h=(k-5)/2;
 const lane=r=>Array.from({length:h},(_,i)=>[r+4*i,r+4*i+2,r+4*i+4]);
 checkPack([[[5,6,7],[1,3,5],[0,1,2],[0,4,8],...lane(8),[7+4*h,8+4*h,9+4*h],...lane(7).reverse()]],2*k);
}
let accepted=0;
for(let a=3;a<=13;a++)for(let b=3;b<=13;b++){
 const P=a+b-1,p=1n<<BigInt(P-2),q=p<<1n;
 const A=edges(P,a).filter(([X])=>X&p&&!(X&q));
 const B=edges(P,b).filter(([Y])=>Y&q&&!(Y&p));
 const actual=[];
 for(const [X,x] of A)for(const [Y,y] of B){
  const z=X&Y;
  if(x!==y&&one(z))actual.push([x,y,Math.log2(Number(z))]);
 }
 const expected=theory(a,b);
 if(JSON.stringify(actual.sort())!==JSON.stringify(expected.sort()))throw Error("census");
 for(const [x,y,t] of expected){
  const [aa,bb]=rec(a,b,y-x,t);
  if(aa.length!==a||bb.length!==b||col(aa)!==x||col(bb)!==y||!aa.includes(P-2)||!bb.includes(P-1)||String(inter(aa,bb))!==String(t)||aa.some(i=>!aa.includes(x-i))||bb.some(i=>!bb.includes(y-i)))throw Error("formula");
 }
 accepted+=expected.length;
}
console.log({orderedSizes:121,accepted,oddTripleCharts:49,clusterCharts:2,tripleCycle});
```
