# Four-rail 84-step bank and six-rail uniqueness at spacing 96

Use the shortcut Collatz map T(x)=x/2 for even x and (3x+1)/2 for odd x.
Fix L=84, h=53, M=2^84, A=3^53, A-M=40432553845953101497907 >0.

**Results in the equal-odd-count, strictly noncontracting prefix model:**
* At spacing 48 there are at least ten distinct reusable four-rail gates
  (we give and replay ten; this is a lower bound, not a complete census).
  The all-gate 2-adic survivor set for four equally spaced rails at this
  clock therefore has Hausdorff dimension at least log_2(10)/84 =
  0.0395467630...
* At spacing 96 there is EXACTLY ONE six-rail gate. A full finite
  interval decoder visited 854,000 nodes and found only the already
  identified witness. Consequently the unique 2-adic start that
  repeats this same six-rail clock indefinitely is a negative rational.
  No positive integer can traverse six-rail spacing-96 gates forever
  at (84,53).

The statements concern the particular equal-count reusable clock;
they do not exclude other lengths, spacings or arbitrary Collatz
parallel trajectories.

## Receipts and complete interval decoder

For the mask b_0,...,b_(L-1) in chronological, low-first order,
write C=sum_{i:b_i=1}2^i 3^(h-S_(i+1)), where S is cumulative odd count.
Then T^L(x)=(A x+C)/M in its cylinder. For rails x+jd with the same h
to end at y+jd, their receipts satisfy C_j-C_(j+1)=d(A-M)=D.
At stage i keep the number of odd letters a_j, prefix receipts,
and residuals R_j=(D-C_j^prefix+C_(j+1)^prefix)/2^i.
The next bit of rail j+1 is forced by
b_(j+1)=(b_j-R_j) mod2, with b_0 the only free binary choice.
Update R_j to (R_j-b_j*3^(h-a_j-1)+b_(j+1)*3^(h-a_(j+1)-1))/2,
omitting terms with b=0.

For an individual rail, precompute the exact minimum and maximum
remaining receipt divided by 2^i conditional on (i,a), via
min/max recurrence over the two next bits; discard states failing
3^a>2^i at i>0 or final total h. At a joint node, let
s_j=R_0+...+R_(j-1). The unknown normalized remaining receipt U_0
must lie in the intersection of [min(i,a_j)+s_j,max(i,a_j)+s_j]
over every rail. An empty intersection prunes; otherwise branch on
both possibilities for b_0. This bound is only a necessary condition,
but each terminal state is checked exactly (all remaining receipts
zero). Every valid mask tuple follows exactly one branch, so
exhaustion certifies uniqueness. The ordering uses the known witness
first just to find other gates quickly; it does not remove branches.

Any resulting mask tuple determines a unique first-rail residue
x=-C_0/A mod M, because A is odd; subsequent rails have residues
x+jd by the receipt relation and the parity-cylinder bijection.
For the explicit gates below we additionally replayed all steps
at the least positive representatives. Strict prefix 3^a>2^i
guarantees every nonnegative lift by M stays above its own start.
Any universally no-drop progression must have strict prefix slope:
if 3^a<2^i, sufficiently large lifts fail, and equality is impossible
at a positive prefix by prime factorization.

## Verified gates

```json
{
  "4": {
    "nodes": 48985,
    "gates": [
      {
        "x": "16512463319422491519397487",
        "y": "16546979553352000743186817",
        "C": "103165492563192307350873571",
        "masks": [
          "320510677447290583169391",
          "5391693331282270455752159",
          "5954155628424950703902671",
          "1783710177675894574690047"
        ]
      },
      {
        "x": "9136542166990244131679855",
        "y": "9155640409368879725213566",
        "C": "101887717490270390937822691",
        "masks": [
          "400176890260578578905455",
          "1576569324842146156144095",
          "6884566877641078762033103",
          "5698649815788236478230271"
        ]
      },
      {
        "x": "1894899306345661064326767",
        "y": "1898860240972159848432688",
        "C": "103653081058245154375312867",
        "masks": [
          "414117368575938231187823",
          "1581394373396519848666591",
          "6860923267827759809744847",
          "5712796522937732680265471"
        ]
      },
      {
        "x": "7465180093373761007693423",
        "y": "7480784664142177165302925",
        "C": "110631780528971025998783971",
        "masks": [
          "6053979108925234508118383",
          "5814284498911870095877599",
          "1801867721446413316313039",
          "2134202341417760025620223"
        ]
      },
      {
        "x": "10338454173666797622177391",
        "y": "10360064789589139273090063",
        "C": "111418469600110480391775715",
        "masks": [
          "6054043672529492491549039",
          "5815732568321656295679455",
          "1802079859003260976156623",
          "2134414478974607685463807"
        ]
      },
      {
        "x": "12343578360990878463733359",
        "y": "12369380316156105141793915",
        "C": "113596993181727431018522083",
        "masks": [
          "6072896244972823653300591",
          "5815990822738688229402079",
          "1802116752491408395259855",
          "2134451372462755104567039"
        ]
      },
      {
        "x": "4426655467982415802445423",
        "y": "4435908568062190328511424",
        "C": "115503201315642262816925155",
        "masks": [
          "6072928526774952645015919",
          "5816013881168780366341599",
          "1802093694061316258320335",
          "2134428314032662967627519"
        ]
      },
      {
        "x": "17728497578290660046581359",
        "y": "17765555705705923220634370",
        "C": "105822963084558830125819363",
        "masks": [
          "320344425369022290901359",
          "5311479212880310692373983",
          "5939979160494986527428559",
          "598391254169816573816575"
        ]
      },
      {
        "x": "5332285560757841360629359",
        "y": "5343431712136574531891353",
        "C": "106970498139896153912747491",
        "masks": [
          "1297874287323038850136431",
          "6071780216622323571779039",
          "5944701526977856172642255",
          "1755371042472879651172095"
        ]
      },
      {
        "x": "6807187668232042281479791",
        "y": "6821416828195256362108600",
        "C": "103883621148544487683892707",
        "masks": [
          "1375158509517259197299055",
          "5909404998990094738810335",
          "1786081481762065335898063",
          "6789352680014684209688319"
        ]
      }
    ],
    "d": "48"
  },
  "6": {
    "nodes": 854000,
    "gates": [
      {
        "x": "15202821192441695332868031",
        "y": "15234599863044378638195371",
        "C": "91342103464067923540718323",
        "masks": [
          "591881106137432362400191",
          "5496372649945394950003551",
          "5284548768866587938582911",
          "1605485828458325059935903",
          "415403630237692136730431",
          "1847916357548063700511455"
        ]
      }
    ],
    "d": "96"
  }
}
```

The six-rail unique gate has C=91342103464067923540718323.
Its repeated fixed point is -C/(A-M), strictly negative, with odd
denominator and hence a well-defined 2-adic number. For k repeated
gates, the first-rail start satisfies
(A-M)x+C=0 mod M^k (by multiplying the iterate around the fixed point;
A and A-M are odd). Thus for positive x,
(A-M)x+C>=M^k. This explicitly bounds repetition length in terms of
the starting value and rules out infinite traversal of the unique gate.

For the four-rail bank, each gate has one distinct input residue mod M
and affine form (A x+C_i)/M, mapping its 2-adic cylinder bijectively
onto Z_2. Its inverse contracts by 2^-84. Any k-gate word therefore
has exactly one input cylinder mod 2^(84k); all ten branches have
disjoint first-level residues. Arbitrarily concatenate the verified
gates to obtain a self-similar 2-adic subset with exact dimension
log_2(10)/84, by the usual uniform cylinder measure. Positive integer
lifts exist for every finite word, but this does not imply a positive
integer exists in the infinite intersection.

## Exact replay code

The following JavaScript computes the decoder with BigInt. For full
six-rail exhaustion set the limit above one; for four-rail lower bound
stop at ten. Node counting includes interval-pruned nodes but not
invalid successor states, which explains possible differences from
other decoder counters.

```js
function scan(L,h,d,rails,limit,firstMask){const p3=Array.from({length:h+1},(_,i)=>3n**BigInt(i)),p2=Array.from({length:L+1},(_,i)=>2n**BigInt(i)),D=d*(p3[h]-p2[L]);let mn=Array.from({length:L+1},()=>Array(h+1).fill(null)),mx=Array.from({length:L+1},()=>Array(h+1).fill(null));mn[L][h]=mx[L][h]=0n;for(let i=L-1;i>=0;i--)for(let a=0;a<=h;a++){if(i&&p3[a]<=p2[i])continue;for(let b=0;b<=1;b++){if(a+b>h||mn[i+1][a+b]===null)continue;const z=b?p3[h-a-1]:0n,lo=z+2n*mn[i+1][a+b],hi=z+2n*mx[i+1][a+b];if(mn[i][a]===null||lo<mn[i][a])mn[i][a]=lo;if(mx[i][a]===null||hi>mx[i][a])mx[i][a]=hi;}}
let nodes=0;const masks=[],depth=Array(L+1).fill(0);function rec(i,a,R,m){nodes++;depth[i]++;if(nodes%1000000===0)console.log({rails,nodes,leaves:masks.length});let lo=null,hi=null,cum=0n;for(let j=0;j<rails;j++){if(mn[i][a[j]]===null)return;let l=mn[i][a[j]]+cum,u=mx[i][a[j]]+cum;lo=lo===null||l>lo?l:lo;hi=hi===null||u<hi?u:hi;if(lo>hi)return;if(j<rails-1)cum+=R[j]}if(i===L){masks.push(m.map(String));console.log({rails,nodes,leaf:masks[masks.length-1]});return}let z0=Number((firstMask>>BigInt(i))&1n);for(let t=0;t<2;t++){let b0=z0^t;let b=[b0];for(let j=0;j<rails-1;j++)b.push(Number((BigInt(b[j])-R[j])&1n));const a1=a.map((x,j)=>x+b[j]);if(a1.some((x,j)=>x>h||mn[i+1][x]===null))continue;const z=b.map((v,j)=>v?p3[h-a[j]-1]:0n);const R1=R.map((r,j)=>(r-z[j]+z[j+1])/2n);rec(i+1,a1,R1,m.map((x,j)=>x+(b[j]?p2[i]:0n)));if(masks.length>=limit)return;}}
rec(0,Array(rails).fill(0),Array(rails-1).fill(D),Array(rails).fill(0n));return {nodes,masks,depth,L,h,d:String(d)}}
console.log(scan(84,53,96n,6,3,591881106137432362400191n));
console.log(scan(84,53,48n,4,10,320510677447290583169391n));
```

The marked rail condition is a simultaneous receipt, not four or six
independent gate counts. Even at the same clock a four-rail bank has
positive-dimensional freedom while the spacing-96 six-rail bank has
only one contracting inverse branch, forcing negative periodicity
for an infinite traversal. This is a finite sharp distinction,
not a proof of ordinary Collatz.
