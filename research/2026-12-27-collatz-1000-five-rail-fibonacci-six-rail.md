# A thousand five-rail gates; Fibonacci six-rail renewal

The strict prefix-slope model and exact receipt-interval decoder are
defined in [the preceding 84-clock proof](https://github.com/eliottcassidy2000/math/commit/519496a39b622b43d0d7de6fd79a13d6c6971be1).
The new results are:

1. At (L,h,d)=(84,53,48), there are at least **1,000 distinct
   five-rail gates**. (This is a lower bound; the decoder stopped at
   the thousandth leaf.) The first four rails of each are also a
   distinct four-rail gate. Both five- and four-rail perpetual 2-adic
   survivor sets therefore have Hausdorff dimension at least
   log_2(1000)/84=0.11864028910312008.
2. At spacing 96, the unique six-rail 84-step gate A can be freely
   combined with a genuinely new 168-step gate B. They form a
   **prefix-free unequal-length renewal alphabet**, improving the
   dimension lower bound from 1/168 to log_2(phi)/84=
   0.008264784686078778, where phi=(1+sqrt(5))/2. At total length
   84m the six-rail bank contains at least F_(m+1) distinct gates.
   This does not need a third 168-step witness.

## Five-rail certificate

Stop the exact decoder after 1,000 leaves, exploring bit choices
matching the mask 1614788189959698032536431 first. The search visits
5,905,249 nodes. Recompute x=-C_0/3^53 mod2^84 at every leaf. All
1,000 residues are distinct. Direct exact evaluation at each least
positive representative checked all 420,000 shortcut steps: parity,
strict prefix slope, no drop relative to the corresponding rail start,
53 odd letters, and literal output spacing 48. The first and last
receipts are [x,y,C]:

    first = ["2191276763168886218378351","2195857219754844000892186","98731967603112297918508003"]
    last  = ["5599969396394006750776431","5611675091052942001730647","81570722566345385483578339"]

The first masks are ["1614788189959698032536431","6398141165784738669689823","406047186293326798371279","602598265418510675340543","6086943548040763288186543"].
The last masks are ["6559983180869061768555375","5986253747957768473181151","1685539510679118774778319","6760997373934581247765759","5097168275340505298366127"].
As a reproducibility fingerprint, accumulate all 5,000 masks in this
depth-first order via H <- (1000003 H+mask) mod(2^127-1), starting
H=0. Final H=120959548350623058861909290744796596450. This checksum
does not replace the exact replay.

Each gate inverse maps Z_2 onto one 2^-84 cylinder, and the cylinders
are disjoint. Standard cylinder mass calculation gives the claimed
log_2(1000)/84 dimension for the subbank.

## Six-rail unequal-length composition

Gate A has x_A=15202821192441695332868031, y_A=15234599863044378638195371,
spacing 96, length 84 and odd count 53.

The newly found B has
x_B=256412220963287375656417853301146251661277996654623,
y_B=257485305465696557477778892397454361909807257609544,
spacing 96, length 168 and odd count 106. Independent direct replay
on all six rails checked all 1008 steps and the strict prefix slopes.
Its six masks are:

    ["11448099197824944627913976175171487802463821847391","106321271701331965288826479559700454401549240562047","96415353514374494308261131807262145373107595878047","31783972243679558371804369797372889123084133150527","8034476585184589067217480880561237039168820832991","132424161404823630900569050216135480215724520732159"]

The key marker is

    x_B mod 2^84 = 15080834510302062174937119 != x_A.

Thus A's input cylinder is disjoint from the longer B's input
cylinder, rather than B merely splitting A's cylinder. Their inverse
similarities have contraction ratios r=2^-84 and r^2=2^-168.
Both map all of Z_2 onto their respective cylinders (the odd factors
3^53 and 3^106 are invertible). Consequently every word in A,B with
total time 84m has a distinct input residue modulo 2^(84m): compare
the first differing letter, whose cylinders are disjoint, and pull
back through the common prefix. Each composition is a genuine
strict-prefix gate at exactly that clock with 53m odd steps per rail,
preserving all five gaps. The number of compositions of m into parts
1,2 is F_(m+1), giving the asserted finite lower bound.

For infinite words take probabilities phi^-1 for A and phi^-2 for B.
They sum to 1. A cylinder of total time 84m then has mass phi^-m.
For an arbitrary dyadic ball in the survivor tree, select the smallest
gate-prefix cylinder containing it; the remaining unmatched depth is
<168, so its measure is at most a constant times diameter^s with
s=log_2(phi)/84. This proves the lower Hausdorff bound, and the
standard cover by gate boundaries proves equality for this two-gate
subbank. This calculation retains variable physical time, rather than
counting two gates as if both had length 168.

Every finite A/B word has infinitely many positive integer lifts;
any periodic renewal tape gives a negative rational fixed point
(up to a finite initial affine inversion), since every gate's forward
multiplier exceeds one and its receipt is positive. Existence of a
positive nonperiodic infinite address is not proved.

## Replay

The following exact decoder is the previous interval proof, with
no leaf-store side effects, followed by the five-rail verification.
It reproduces the 1,000-leaf certificate without external data.

```js
function scan(L,h,d,rails,limit,firstMask){const p3=Array.from({length:h+1},(_,i)=>3n**BigInt(i)),p2=Array.from({length:L+1},(_,i)=>2n**BigInt(i)),D=d*(p3[h]-p2[L]);let mn=Array.from({length:L+1},()=>Array(h+1).fill(null)),mx=Array.from({length:L+1},()=>Array(h+1).fill(null));mn[L][h]=mx[L][h]=0n;for(let i=L-1;i>=0;i--)for(let a=0;a<=h;a++){if(i&&p3[a]<=p2[i])continue;for(let b=0;b<=1;b++){if(a+b>h||mn[i+1][a+b]===null)continue;const z=b?p3[h-a-1]:0n,lo=z+2n*mn[i+1][a+b],hi=z+2n*mx[i+1][a+b];if(mn[i][a]===null||lo<mn[i][a])mn[i][a]=lo;if(mx[i][a]===null||hi>mx[i][a])mx[i][a]=hi;}}
let nodes=0;const masks=[],depth=Array(L+1).fill(0);function rec(i,a,R,m){nodes++;depth[i]++;if(nodes%1000000===0)console.log({rails,nodes,leaves:masks.length});let lo=null,hi=null,cum=0n;for(let j=0;j<rails;j++){if(mn[i][a[j]]===null)return;let l=mn[i][a[j]]+cum,u=mx[i][a[j]]+cum;lo=lo===null||l>lo?l:lo;hi=hi===null||u<hi?u:hi;if(lo>hi)return;if(j<rails-1)cum+=R[j]}if(i===L){masks.push(m.map(String));return}let z0=Number((firstMask>>BigInt(i))&1n);for(let t=0;t<2;t++){let b0=z0^t;let b=[b0];for(let j=0;j<rails-1;j++)b.push(Number((BigInt(b[j])-R[j])&1n));const a1=a.map((x,j)=>x+b[j]);if(a1.some((x,j)=>x>h||mn[i+1][x]===null))continue;const z=b.map((v,j)=>v?p3[h-a[j]-1]:0n);const R1=R.map((r,j)=>(r-z[j]+z[j+1])/2n);rec(i+1,a1,R1,m.map((x,j)=>x+(b[j]?p2[i]:0n)));if(masks.length>=limit)return;}}
rec(0,Array(rails).fill(0),Array(rails-1).fill(D),Array(rails).fill(0n));return {nodes,masks,depth,L,h,d:String(d)}}
const B=scan(84,53,48n,5,1000,1614788189959698032536431n);
const M=2n**84n,A=3n**53n;
function eg(a,b){if(!b)return [a,1n,0n];let [g,x,y]=eg(b,a%b);return [g,y,x-a/b*y]}
const inv=eg(A,M)[1], seen=new Set;
let H=0n, steps=0;
for(const row of B.masks){
 let a=0,C=0n,mask=BigInt(row[0]);
 for(let i=0;i<84;i++)if((mask>>BigInt(i))&1n){a++;C+=2n**BigInt(i)*3n**BigInt(53-a)}
 if(a!==53)throw Error("count");
 const x=(-C*inv%M+M)%M,y=(A*x+C)/M;
 if(seen.has(String(x)))throw Error("duplicate");seen.add(String(x));
 for(let j=0;j<5;j++){let z=x+48n*BigInt(j),a=0,mask=BigInt(row[j]);
   for(let i=0;i<84;i++){let b=z&1n;if(b!==((mask>>BigInt(i))&1n))throw Error("parity");
     a+=Number(b);if(3n**BigInt(a)<=2n**BigInt(i+1))throw Error("ballot");
     z=(z*(b?3n:1n)+b)/2n;if(z<=x+48n*BigInt(j))throw Error("drop");steps++}
   if(z!==y+48n*BigInt(j)||a!==53)throw Error("exit")}
 for(const m of row)H=(1000003n*H+BigInt(m))%((1n<<127n)-1n);
}
if(seen.size!==1000||steps!==420000||B.nodes!==5905249||H!==120959548350623058861909290744796596450n)throw Error("replay");
console.log("verified",seen.size,steps,B.nodes,String(H));
```
