# The widened center budget has exact slope 650831/2002 and an eventual period

Consider the [fixed-offset actual widening](https://github.com/eliottcassidy2000/math/blob/14cae0279a53ba57a9e2dd5a826dab4c18f17471/research/collatz-widened-exact-center-budgets-at-4-16-64.md) of the 30-wrap Collatz board, with length 888D and distance 192D. Count fresh CRT conditions by the same nonexceptional-prime affine-center model, beyond the 72D forced centers. On both rails the exact leading growth rate is
```
rho=650831/2002 = 325.0904095904... .
```
In fact the true optimum is rho·D+O(1). Its bounded correction is eventually constant on each feasible residue class modulo **2,378,376** in the formal widened layout. Restricted to the actual widening D=4^u, the correction is eventually periodic with period **dividing 990 in u**. This does not assert that the cut lower bound is always exact, or give the transition time to eventual periodicity. In addition, the replay extends exact finite budgets to **83,224 plus / 83,222 minus at D=256** and **332,893 on either rail at D=1,024**.

## 1. Replace enumeration of products by a rational denominator census

Use the ten given order functions m_i=alpha_i M+beta_i, where the reflected rail uses beta_i^−=12(alpha_i−1)−beta_i^+, and s=1 on plus, −1 on minus. The widened lower order is Dm_i+(1−D)s and the gap is 12D. Every wrap slope is n/242 with n=242 j alpha_i integral. Keep n<31·242; no equality occurs in this template. Different slopes have disjoint product windows for sufficiently large roots, as established in the earlier physical construction. Normalize a product P at slope n/242 as **P/n**, the common address of its CRT center.

Relative to DM/242 the two endpoints at vertex i are independent of j and equal
```
D·(beta_i−s)/(242 alpha_i)+s/(242 alpha_i),
D·(beta_i−s+12)/(242 alpha_i)+s/(242 alpha_i).
```
Sort these 20 affine endpoints lexicographically by slope and intercept (their order is then valid for large D). On each resulting half-open interval, each wrap slope n has one constant mask. A center of reduced denominator f is available at exactly the slopes n divisible by f. This depends only on f and the interval. Its *type* is the full stock vector of products by mask, including an anchor flag when mask 584 is present. Possible denominators f are just divisors of the finitely many wrap numerators n. For an absolute center interval [a,b) the type counts are formed by
```
# reduced denominator exactly f in [a,b)
 = sum_(e|f) mu(f/e) [ceil(e b)−ceil(e a)]
 = phi(f)(b−a)+O(tau(f)).
```
The first equality is ordinary Möbius inversion on denominator divisors and has the correct half-open endpoint signs. This gives an exact count for any D without enumerating O(D) products.

Let P0=2,378,376, the lcm of 242 and the slope denominators of the 20 endpoint functions. For every endpoint a, replacing D by D+P0 moves a by an integer, since the DM/242 coefficient also has denominator dividing P0. Thus *every type stock and every seeded read stock* changes by exactly P0 times its leading density. Intercepts need not themselves have denominator dividing P0; they cancel in differences. The [rail reflection](https://github.com/eliottcassidy2000/math/blob/c5b45a4a593a5080390cb49fcd757d7238e68c48/research/collatz-widened-center-reflection-eighteen-boundary-centers.md) explains the identical leading inventories: the leading endpoint slopes reflect about 6/242, reversing their order. The reduced denominator f grids have uniform density phi(f) per unit on either ray; the endpoint assignment may still differ.

## 2. An exact homogeneous certificate proves the optimal growth rate

Apply the earlier [325-center cut price](https://github.com/eliottcassidy2000/math/blob/e2774493139cba2b0779dc82f902864239f55c9b/research/collatz-optimal-distance-192-bank-exact-325-new-centers.md). It requires 1872D price units. A new center charges at most four plus its stock bonus above four. In the leading census multiplied by P0, the total prices from seeded centers and the new-center bonuses are respectively **505,513,008** and **854,057,952** on either rail. Thus the lower slope is (1872P0−505513008−854057952)/(4P0)=rho. Rounded censuses introduce bounded errors only.

For the reverse inequality, take the **integer stock increment when D increases by P0**. Buy every bonus-bearing type in that increment, then the selected price-four types listed by the replay, and no lower-priced type. The supplied read vector has exactly 888P0 distinct stock places, minimum distance 192P0, and uses **773,187,228=rho·P0** fresh centers. This is a witness on the increment inventory, not a claim that all finite-D budgets are exactly proportional. The replay verifies the same leading type capacities on both rails without an optimization oracle.

For a fixed residue r modulo P0, begin at any sufficiently large feasible D in that residue. The known [888D optimal-length read banks](https://github.com/eliottcassidy2000/math/blob/ada2a00560221cebc511c7874e72760be206b3ba/research/collatz-moving-root-complete-stock-profile-all-distances-and-widenings.md) guarantee a start in each residue actually needed along powers of four. The combinatorial model can then be stepped by P0, even though intermediate synthetic steps need not be actual Collatz widenings. Type stocks add and code distances add under concatenation, so Opt(D+P0)≤Opt(D)+rho P0. On this residue, Opt(D)−rho D belongs to one integer translate, is bounded below by the cut, and is nonincreasing. It must eventually be constant. Only finitely many residues occur, so the asymptotic and eventual periodic conclusion holds on the actual powers of four. The residue sequence 4^u modulo P0 has two transient entries and a cycle of length 990 (equivalently the order of 4 modulo 297297 is 990). The conclusion on the optimum is a period **dividing** 990, not a minimality claim.

The witness for each individual widening uses distinct physical products on a common large-root progression via the already established grouped CRT lift. It does not claim a square-root aperture, a full-square wrap cap, or a relation to descent.

## 3. Integer replay for the growth and the larger exact rows

```js
const layout=(neg)=>{
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]], A=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768],price=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const gcd=(a,b)=>b?gcd(b,a%b):a, rat=(a,b)=>{let g=gcd(Math.abs(a),b);return [a/g,b/g];}, lcm=(a,b)=>a/gcd(a,b)*b;const s=neg?-1:1;
const R=Z.map(([a,b,d],i)=>{let beta=neg?12*(a-b)-d:d;return {low:[rat(beta-b*s,242*a),rat(b*s,242*a)],high:[rat(beta-b*s+12*b,242*a),rat(b*s,242*a)],wraps:Array.from({length:30},(_,j)=>(j+1)*a*242/b).filter(n=>n<31*242)};});
let ep=R.flatMap(x=>[x.low,x.high]);const rc=([a,b],[c,d])=>a*d-c*b;const cmp=([a,b],[c,d])=>rc(a,c)||rc(b,d);ep=ep.sort(cmp).filter((x,i,a)=>!i||cmp(x,a[i-1]));
const F=new Set();for(let {wraps} of R)for(let n of wraps)for(let f=1;f*f<=n;f++)if(n%f===0){F.add(f);F.add(n/f);}
const divs=[...F].sort((a,b)=>a-b);const ph=n=>{let r=n;for(let i=2;i*i<=n;i++)if(n%i===0){r=r/i*(i-1);while(n%i===0)n/=i;}return n>1?r/n*(n-1):r;};
let rows=[],den=1;for(let i=0;i<ep.length-1;i++){
 const L=ep[i],H=ep[i+1];const diff=rat(H[0][0]*L[0][1]-L[0][0]*H[0][1],H[0][1]*L[0][1]);den=lcm(den,diff[1]);let masks=new Map();
 for(let [k,v] of R.entries())if(cmp(v.low,L)<=0&&cmp(H,v.high)<=0)for(let n of v.wraps)masks.set(n,(masks.get(n)??0)|(1<<k));
 let groups=[];
 for(let f of divs){let vals=A.map(()=>0);
 for(let [n,m] of masks)if(n%f===0)vals[A.indexOf(m)]++;
 if(vals.some(x=>x))groups.push([f,ph(f),vals]);
 }
 rows.push({L,H,diff,groups});
}
let S=0,B=0, stock=A.map(()=>0),base=A.map(()=>0),types=new Map(),density=0;const i584=A.indexOf(584);
for(let r of rows)for(let [f,phi,vals] of r.groups){let count=(den/r.diff[1])*r.diff[0]*phi;if(!count)continue;
 vals.forEach((v,i)=>stock[i]+=v*count);
 let c=A.reduce((z,a,i)=>z+(price.get(a)??0)*vals[i],0);
 if(vals[i584]){S+=c*count;vals.forEach((v,i)=>base[i]+=v*count);}
 else{B+=Math.max(0,c-4)*count;let key=vals.join();types.set(key,(types.get(key)??0)+count);}
}
return {A,ep,rows,den,S,B,stock,base,types:[...types].map(([k,v])=>[k.split(",").map(Number),v]),gcd,rat};};
const leadX=[80472744,57081024,114162048,0,147851352,33689304,80472744,57081024,0,0,0,228324096,171243072,0,57081024,0,57081024,57081024,57081024,171243072,0,33689304,0,80472744,171243072,0,57081024,57081024,171243072,171243072];
const leadY=[[0,20790],[1,62370],[2,41580],[3,41580],[4,124740],[5,62370],[6,124740],[7,83160],[8,124740],[9,124740],[10,124740],[11,609840],[12,124740],[13,249480],[14,249480],[15,914760],[16,249480],[17,1829520],[18,249480],[19,45163008],[20,2938320],[21,1829520],[22,914760],[23,498960],[24,5488560],[25,1829520],[26,3659040],[27,55471944],[31,30030],[50,51480],[52,34320],[54,51480],[56,102960],[58,85800],[59,68640],[60,388080],[63,879120],[65,171600],[66,776160],[67,849420],[68,1164240],[70,171600],[71,1132560],[73,343200],[74,1698840],[75,3492720],[77,343200],[78,1552320],[79,514800],[80,3397680],[82,686400],[83,1029600],[84,921888],[85,10810800],[86,7913664],[90,95040],[95,190080],[98,712800],[105,712800],[108,2316600],[112,2316600],[116,45740376],[123,4790016],[127,11975040],[128,10977120],[129,11975040],[130,97356600],[131,2419956],[132,6735960],[137,772200],[139,1544400],[140,6733584],[141,12231648],[142,1544400],[143,12231648],[144,2059200],[145,20386080],[146,18347472],[147,3088800],[148,24463296],[149,40772160],[150,36694944],[151,14208480],[154,4324320],[158,6054048]];
const more=[[256,0,83224,[8663,6144,12288,0,15913,3625,8663,6144,0,0,0,24576,18432,0,6144,0,6144,6144,6144,18432,0,3625,0,8663,18432,0,6144,6144,18432,18432],[[23,3],[24,7],[25,4],[27,5],[29,7],[30,14],[32,9],[33,14],[37,13],[38,66],[39,13],[40,26],[43,96],[45,26],[46,195],[47,27],[48,4862],[50,195],[51,101],[52,53],[53,593],[54,197],[55,394],[57,5820],[60,3],[62,7],[68,1],[87,5],[89,4],[93,11],[95,10],[96,8],[97,42],[100,95],[102,18],[103,85],[104,91],[107,18],[108,122],[110,37],[111,183],[114,38],[115,166],[116,55],[117,365],[120,111],[121,1121],[122,1164],[123,745],[127,10],[131,26],[132,20],[135,77],[138,53],[142,79],[144,103],[145,250],[149,249],[153,4921],[167,1289],[168,92],[170,1289],[171,11568],[172,259],[173,1243],[178,494],[179,66],[180,82],[181,494],[183,987],[184,1316],[185,167],[186,1317],[187,221],[188,2193],[190,331],[191,2633],[192,4389],[193,3949],[194,1697],[195,659],[199,466],[206,651]]],[256,1,83222,[8662,6144,12288,0,15914,3626,8662,6144,0,0,0,24576,18432,0,6144,0,6144,6144,6144,18432,0,3626,0,8662,18432,0,6144,6144,18432,18432],[[15,3],[16,13],[17,7],[18,14],[20,9],[24,13],[25,66],[26,26],[29,96],[31,26],[32,195],[33,27],[34,4862],[36,195],[37,101],[38,53],[39,593],[40,197],[41,394],[43,5716],[47,7],[72,11],[73,10],[74,42],[79,18],[80,85],[81,91],[82,126],[83,18],[86,37],[87,183],[88,375],[90,38],[92,55],[93,365],[95,73],[96,111],[97,1020],[99,1552],[100,497],[106,20],[109,77],[116,78],[118,103],[123,249],[127,5171],[139,1289],[140,176],[142,1289],[143,11485],[144,260],[145,1241],[150,494],[151,66],[152,82],[153,494],[155,987],[156,1316],[157,167],[158,1317],[159,221],[160,2193],[162,331],[163,2633],[164,4389],[165,3949],[166,1697],[167,659],[171,466],[178,651],[183,10],[191,3]]],[1024,0,332893,[34649,24576,49152,0,63655,14503,34649,24576,0,0,0,98304,73728,0,24576,0,24576,24576,24576,73728,0,14503,0,34649,73728,0,24576,24576,73728,73728],[[1,1],[24,10],[25,26],[26,17],[29,53],[30,27],[31,54],[33,36],[34,55],[36,52],[38,54],[39,261],[40,54],[41,106],[43,109],[44,395],[46,109],[47,789],[48,108],[50,1267],[51,788],[52,394],[53,214],[54,2363],[55,788],[57,34028],[58,9724],[88,21],[90,15],[92,23],[94,46],[96,37],[97,30],[101,378],[103,73],[104,335],[106,502],[108,74],[109,487],[111,148],[113,1504],[115,147],[116,668],[117,221],[118,1463],[120,296],[121,445],[122,1740],[123,4655],[124,4586],[128,40],[136,309],[143,306],[146,998],[150,998],[155,19691],[162,2062],[169,4727],[171,5155],[172,41915],[173,6197],[174,2903],[181,332],[183,665],[184,2899],[185,5266],[186,665],[187,5266],[188,888],[190,7899],[191,1330],[192,10533],[193,17555],[194,15799],[195,14894],[200,1861],[207,2607]]],[1024,1,332893,[34649,24576,49152,0,63655,14503,34649,24576,0,0,0,98304,73728,0,24576,0,24576,24576,24576,73728,0,14503,0,34649,73728,0,24576,24576,73728,73728],[[1,1],[20,10],[22,17],[24,17],[25,53],[26,27],[27,54],[29,36],[30,55],[32,52],[34,54],[36,54],[37,106],[39,109],[40,395],[43,789],[44,108],[45,19445],[46,1267],[47,788],[48,394],[50,2363],[51,788],[52,1574],[53,24504],[83,21],[85,15],[87,23],[89,46],[92,29],[93,167],[96,378],[99,335],[100,365],[101,502],[103,74],[104,488],[106,148],[107,731],[108,1504],[110,147],[111,668],[113,1463],[115,296],[116,445],[117,395],[118,4655],[120,3739],[123,40],[128,82],[131,309],[138,306],[141,998],[145,998],[149,19691],[157,2062],[163,5156],[164,4727],[166,5155],[167,41915],[169,2903],[170,1041],[174,1975],[176,332],[177,1975],[178,665],[179,3949],[180,5266],[181,665],[183,888],[184,8776],[185,7899],[186,1330],[187,10533],[188,17555],[190,6118],[191,16065],[195,1861],[202,2607]]]];
const price=new Map([[3,4],[5,4],[9,2],[36,2],[48,4],[72,4],[208,4],[260,2],[386,4],[768,2]]);
const w=(A,V)=>A.reduce((s,a,j)=>s+(price.get(a)??0)*V[j],0);
const parity=v=>v.toString(2).replace(/0/g,"").length%2;
const P=2378376,Q=9513504;
function verify(A,D,force,groups,nforce,X,Y,target){
 const cap=force.slice();let n=nforce;
 for(const [i,k] of Y){const [v,f]=groups[i];if(!Number.isInteger(k)||k<0||k>f)throw Error("capacity");n+=k;v.forEach((b,j)=>cap[j]+=b*k);}
 if(n!==target||X.some((a,j)=>!Number.isInteger(a)||a<0||a>cap[j])||X.reduce((a,b)=>a+b,0)!==888*D)throw Error("bank");
 for(let v=1;v<1024;v++)if(X.reduce((s,k,i)=>s+k*parity(A[i]&v),0)<192*D)throw Error("distance");
}
function mu(n){
 let c=0;for(let p=2;p*p<=n;p++)if(n%p===0){n/=p;c++;if(n%p===0)return 0;}
 if(n>1)c++;return c%2?-1:1;
}
const dcache=new Map();
function terms(f){
 if(!dcache.has(f))dcache.set(f,Array.from({length:f},(_,i)=>i+1).filter(e=>f%e===0&&mu(f/e))
   .map(e=>[BigInt(e),BigInt(mu(f/e))]));
 return dcache.get(f);
}
const ceil=(a,b)=>a>=0n?(a+b-1n)/b:a/b;
function actual(z,rail,D){
 const M=rail?370002123:373421865, U=BigInt(Q), root=BigInt(D)*BigInt(M)*BigInt(Q/242);
 const at=([[a,b],[c,d]])=>root+BigInt(D)*BigInt(a*(Q/b))+BigInt(c*(Q/d));
 const A=z.A, force=A.map(()=>0), T=new Map();
 let S=0,B=0,nforce=0,anchors=0;
 for(const {L,H,groups} of z.rows){
  const l=at(L),r=at(H);
  if(l>r)throw Error("order");
  for(const [f,,v] of groups){
   const n=Number(terms(f).reduce((s,[e,m])=>s+m*(ceil(e*r,U)-ceil(e*l,U)),0n));
   if(n===0)continue;
   const c=w(A,v);
   if(v[A.indexOf(584)]){S+=n*c;anchors+=n;v.forEach((x,j)=>force[j]+=x*n);}
   else if(c>4){B+=n*(c-4);nforce+=n;v.forEach((x,j)=>force[j]+=x*n);}
   else if(c>0){const k=v.join();T.set(k,(T.get(k)??0)+n);}
  }
 }
 if(anchors!==72*D)throw Error("anchors");
 return {S,B,force,nforce,types:[...T].map(([k,n])=>[k.split(",").map(Number),n])};
}
const made=[layout(false),layout(true)];
const canon=z=>JSON.stringify(z.types.map(([v,n])=>[v.join(),n]).sort());
if(canon(made[0])!==canon(made[1]))throw Error("leading reflection");
for(const [i,z] of made.entries()){
 if(z.den!==P || z.S!==505513008 || z.B!==854057952||
    (1872*P-z.S-z.B)/4!==773187228)throw Error("growth");
 // Equality of leading type inventories makes the plus ordering sufficient.
 if(i===0){
  const force=z.base.slice();let nforce=0;
  for(const [v,n] of z.types)if(w(z.A,v)>4){nforce+=n;v.forEach((k,j)=>force[j]+=k*n);}
  verify(z.A,P,force,z.types.filter(([v])=>w(z.A,v)===4),nforce,leadX,leadY,773187228);
 }
}
for(const [D,s,n,X,Y] of more){
 const z=made[s], t=actual(z,s,D);
 if(n!==Math.ceil((1872*D-t.S-t.B)/4))throw Error("integer cut");
 verify(z.A,D,t.force,t.types,t.nforce,X,Y,n);
}

```

Archive transfers: [tournament order-polytope counts](https://github.com/eliottcassidy2000/math/blob/7a42691dde5bb75791fd27a3206b66536445e68c/04-computation/worpitzky_ehrhart.py) motivate separating a dilation density from its boundary; [the LRC totient copy operator](https://github.com/eliottcassidy2000/math/blob/7a42691dde5bb75791fd27a3206b66536445e68c/04-computation/lrc14_totient_copy_operator_codex_s21.py) supplies the reduced-denominator partition; [the square-sum biclique gauge](https://github.com/eliottcassidy2000/math/blob/7a42691dde5bb75791fd27a3206b66536445e68c/05-knowledge/results/session57_square_sum_magic_paths_20261025/integer-bicliques/PRIMARY_CONSTRUCTION.md) suggests certifying witnesses in a common normalized coordinate rather than optimizing pairwise factorizations separately.
