# Exact polar tensor seed counts survive deletion of up to three directions per factor

Delete r_i of the ten isotropic triangle directions in Brouwer–Haemers factor i, where 0≤r_i≤3. Let R=Σr_i and take the ordinary categorical tensor of these k factors. The minimum number of initial known vertices for triangle peeling is exactly
```
5k + max(1,R).
```
This generalizes the [full-factor diagonal bridge](https://github.com/eliottcassidy2000/math/blob/f05d2e23360f0354e5e804998888b58846e62cb0/research/weil_polar_tensor_exact_peeling_seed_number_additive_welding_20261214.md). It matches the **entire ternary nullity**, including free columns, of the [integral deleted-direction switch](https://github.com/eliottcassidy2000/math/blob/8e88dc177121f692ed89dba8dcadf44a3318842c/research/ramanujan_polar_tensor_smith_deleted_direction_switch.md). It is a local reconstruction result, not an asymptotic book-gap claim.

## Normalize the factors and keep the most restrictive one as anchor

Use Q(x)=x₁²+x₂²+x₃²−x₄² on F₃⁴ and the ordered deleted directions
```
(1,0,0,1), (1,0,0,−1), (0,1,0,1).
```
The normalization of any at most three deletions follows from the norm-coordinate argument in the Smith proof: in coordinates Q=N(h)−tz one may send the first omitted point to the vertical axis, use a norm shear fixing it to send the second to the opposite axis, and scale h while fixing both axes to move the third to any specified off-axis isotropic point. Thus independently relabel factors so that type r deletes the first r entries of the common list. Keep one factor with maximum deletion count r as the anchor. Its retained-direction graph is contained in each later factor of type s≤r. Every such graph is connected (seven or more retained directions span, while a hyperplane contains at most four isotropic directions) and has triangles.

## Four base certificates and ten ordered bridges

The replay verifies that the one-factor seed sizes are 6,6,7,8 at types 0,1,2,3. For every 0≤s≤r≤3, it gives 5+s bridge points in the ordered two-factor graph (type r times type s). Start its peeling with the entire diagonal and just these points: it reaches all 6,561 vertices. For each bridge (x,y) the replay also verifies a *shared diagonal page*: some z is adjacent to x in type r and to y in type s. This is needed only at the planted bridges, not at every pair after deletion. All graphs in the certificate have checked degree 20−2r, so the indicated cuts really are applied.

To adjoin a type-s factor in a larger tensor, duplicate the anchor coordinate of the already chosen seed system. Because the retained directions are nested, any peeling triangle across the earlier factors remains a legitimate one after the duplication. Thus we know the full interface above every diagonal label of the anchor/new pair. Plant one point above each of the 5+s bridge labels. Its verified diagonal page transports that point along product walks to fill the bridge fiber exactly as in the undeleted proof; bipartiteness cannot obstruct the walks because the other retained factors are connected and each has triangles. Lifting the two-factor replay from full known fibers then gives all sites. The [fiber-ledger mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/diagonal-bridge-tensor-peeling.md) is retained, but nesting and only the marked common neighbors are the new requirements.

If all factors are full, start with six seeds and buy five per step. Otherwise start with 5+r in a most-restricted factor and buy 5+s for every new type s. These give the stated upper bounds. For the lower bound, F₃ nullity is 5k+1 at R=0, and 2R+(5k−R)=5k+R at R>0 by the integral Smith calculation. Peeling forces evaluation on the initial seed set to be injective on that kernel, since zeros at two vertices of a triangle force a zero at its third, over F₃ as well as for binary data. This proves optimality without expanding any k-factor graph in the certificate.

## Fixed replay

```javascript
const V=Array.from({length:81},(_,j)=>[1,3,9,27].map(p=>Math.floor(j/p)%3));
const cut=["1,0,0,1","1,0,0,2","0,1,0,1"];
const mod=x=>(x%3+3)%3;
function base(r){
 const nxt=V.map(()=>new Int16Array(81).fill(-1)),nei=V.map(()=>[]);
 for(let i=0;i<81;i++)for(let j=i+1;j<81;j++){
  const D=V[j].map((x,k)=>mod(x-V[i][k]));
  if(D.reduce((s,x,k)=>s+(k===3?-1:1)*x*x,0)%3)continue;
  const z=D.find(x=>x);if(cut.slice(0,r).includes(String(D.map(x=>mod(x*z)))))continue;
  const w=V[i].reduce((s,x,k)=>s+mod(-x-V[j][k])*3**k,0);
  nxt[i][j]=nxt[j][i]=w;nei[i].push(j);nei[j].push(i);
 }
 return {nxt,nei};
}
const B=[0,1,2,3].map(base);
function p1(r,S){
 const {nxt,nei}=B[r],P=new Set(S),Q=[...P];
 for(let z=0;z<Q.length;z++){const x=Q[z];for(const y of nei[x])if(P.has(y)){
  const a=nxt[x][y];if(!P.has(a)){P.add(a);Q.push(a);}
 }}
 return Q.length;
}
function p2(r,s,S){
 const A=B[r],C=B[s],Q=[],P=new Uint8Array(6561);
 for(const z of S)if(!P[z]){P[z]=1;Q.push(z);}
 for(let z=0;z<Q.length&&Q.length<6561;z++){
  const x=Math.floor(Q[z]/81),y=Q[z]%81;
  for(const i of A.nei[x])for(const j of C.nei[y])if(P[i*81+j]){
   const w=A.nxt[x][i]*81+C.nxt[y][j];if(!P[w]){P[w]=1;Q.push(w);}
  }
 }
 return Q.length;
}
const seeds={"0":[0,58,24,39,29,9],"1":[0,48,10,25,23,64],"2":[0,49,65,22,63,28,4],"3":[0,70,45,4,50,46,15,33]}, bridge={"1,0":[[16,47],[46,27],[41,63],[74,45],[77,69]],"1,1":[[59,11],[73,38],[18,4],[74,55],[5,71],[11,14]],"2,0":[[42,73],[14,42],[36,24],[51,56],[47,22]],"2,1":[[30,44],[26,20],[78,7],[17,49],[20,42],[22,45]],"2,2":[[22,70],[18,35],[64,57],[69,8],[70,11],[18,14],[64,74]],"3,0":[[42,80],[14,21],[25,13],[54,79],[10,49]],"3,1":[[14,21],[22,80],[45,22],[50,28],[68,75],[23,73]],"3,2":[[13,27],[54,78],[64,35],[9,59],[56,73],[47,28],[31,44]],"3,3":[[59,74],[57,25],[64,78],[29,46],[28,51],[34,79],[73,53],[80,36]],"0,0":[[47,3],[34,67],[15,74],[76,41],[36,8]]};
const dia=Array.from({length:81},(_,i)=>i*82);
for(let r=0;r<=3;r++){
 if(B[r].nei.some(x=>x.length!==20-2*r))throw Error("wrong truncation");
 if(seeds[r].length!==(r===0?6:5+r)||p1(r,seeds[r])!==81)throw Error("base "+r);
 for(let s=0;s<=r;s++){
  const P=bridge[[r,s]];
  if(P.length!==5+s||P.some(([x,y])=>!B[r].nei[x].some(z=>B[s].nxt[y][z]>=0)))throw Error("bridge condition "+[r,s]);
  if(p2(r,s,dia.concat(P.map(([x,y])=>x*81+y)))!==6561)throw Error("bridge closure "+[r,s]);
 }
}
```
