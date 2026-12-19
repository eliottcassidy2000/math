# Exactly two linear startup reports for the eight-row Gilbreath panel

With the fixed eight wheel tests and eight supplied off-wall color rows, **two linear color reports** suffice and one is impossible, even if the report can touch arbitrary off-wall bits in rows 9–13. This reduces the three named raw reports of [the eight-row full-panel certificate](https://github.com/eliottcassidy2000/math/blob/7e684cd4b2cd96d1bf3bb90866d238d0447ea100/research/gilbreath-eight-color-rows-three-extra-bits-sharp.md) by widening the allowed addresses. It uses **nine physical bits**, so this saves transmission, not raw measurements. The supplied source residues, cap 36, and starting prime 3 are unchanged.

| Report | (append, depth, binary bit index; zero-based bit index) |
| --- | --- |
| A | (19, 10, 1) |
| B | XOR of (24, 12, 2), (24, 13, 1), (24, 13, 2), (25, 13, 1), (25, 13, 2), (28, 13, 2), (29, 13, 1), (30, 13, 2) |

The report check clears the wall through depth 83. The previously verified bulk reset at row 83 uses only the eight full supplied rows, so the reports certify the whole finite wall. If one report can be erased, exactly **three** reports suffice: append A XOR B. Conversely any two-report erasure-safe bank would provide a one-report clean bank after erasure, which is impossible.

## Lower bound across all eligible addresses

A candidate linear report clears a bad history only if its linear functional is 1 on that history's full bit difference. The 15 explicit bad tapes below pass the eight predicates, agree with every supplied base color, and have difference masks whose XOR is zero. A one-report certificate would have to map that zero to the XOR of fifteen ones. Each tape rejoins the measured right diagonal through depth 13 at append 84, so the true suffix can be spliced in. All later eligible bits then agree. Thus the lower bound allows reports even across the entire panel. This is stronger than the [lower bound restricted to the original three addresses](https://github.com/eliottcassidy2000/math/blob/7e6333f43d1e83aea67d45ac075af384afd61ee5/research/gilbreath-three-startup-bits-linear-report-lower-bound.md), though that original three-bit support is still more economical if physical reads matter.

## Standalone startup replay

The first check reconstructs the fifteen splices and verifies their odd dependence. The second searches for a surviving bad startup history under the two fixed reports. It merges only identical exact right diagonals, wheel phase, historical wall flag, and two accumulated report disagreements. This is a finite panel result, not a proof of Gilbreath's conjecture.

```js
const lower=(()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}

const N=8192,H=13,D=83,actual=primePanel();
const bank=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
function step(old,u,limit){
 const d=[u];
 for(let i=0;i<Math.min(old.length,limit);i++)d.push(Math.abs(d[i]-old[i]));
 return d;
}
const z=[[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,27,18,9,35,26,35,36,10,1,10,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,2,1,18,9,18,27,1,35,26,9,18,35,35,9,27,18,9,27,18,27,36,26,17,26,17,26,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,9,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,1,35,18,9,35,26,27,36,18,9,10,1,2,7,2,3,1,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,18,1,18,35,35,9,35,18,1,27,10,27,36,10,9,26,1,10,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,1,18,35,1,35,26,17,26,35,35,17,35,26,17,35,26,35,36,18,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,10,1,18,27,1,19,18,9,10,19,19,9,27,18,1,27,10,19,20,10,9,18,1,10,15,2,11,1,13,1,11,19,10,19,11,1,13,1,10,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,10,1,18,27,1,35,26,9,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,10,9,18,19,1,35,26,9,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,1,18,17,26,35,1,35,26,17,26,35,27,17,27,18,9,19,10,19,28,18,9,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,10,9,10,9,18,19,1,35,26,9,18,35,35,9,35,18,1,27,10,27,36,10,9,26,1,10,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,18,1,10,1,18,35,1,35,26,17,26,35,35,17,35,26,17,35,26,35,36,18,9,18,1,2,15,10,11,9,5,1,3,3,2,3,3,1,5,1,2,1,6,6,2,1,2,3,1,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,34,33,34,17,26,27,1,35,26,9,18,35,35,1,35,18,9,35,26,27,36,10,1,18,9,18,23,10,19,9,21,9,19,11,2,11,19,9,21,9,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2],[1,1,18,1,34,17,26,35,1,35,18,1,18,35,35,9,35,18,1,27,10,27,36,10,9,26,1,10,31,18,19,9,29,1,19,27,10,19,19,9,29,1,18,9,14,14,10,9,10,11,9,5,3,3,3,1,3,2,1,5,7,2,1,2,7,3,5,1,2,3,4,3,3,2,3,4,2,4,5,1,5,1,3,2]].map(t=>{let d=[],a=[],bad=false,mask=0n,p=3;for(let k=0;k<t.length;k++){const n=k+1;p+=2*t[k];if(t[k]<1||t[k]>36||((t[k]^actual[k])&7)||bank.get(n)?.some(q=>p!==q&&p%q===0))throw Error("base");d=step(d,t[k],83);a=step(a,actual[k],13);if(d.at(-1)>1)bad=true;for(let j=1;j<a.length;j++)if(n!==j+1){const b=(d[j]^a[j])&7;if(j<=8){if(b)throw Error("base");}else mask|=BigInt(b)<<BigInt(15*n+3*(j-9));}}return {valid:bad&&a.every((x,j)=>d[j]===x),mask};});return {valid:z.every(x=>x.valid),zero:z.reduce((acc,r)=>acc^r.mask,0n)===0n,n:z.length};
})();
const upper=(()=>{
function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}

const N=8192,H=8,D=83,actual=primePanel();
const bank=new Map([[5,[3]],[7,[3]],[8,[5,7]],[10,[3]],[12,[3,5]],[13,[3]]]);
function step(old,u,limit){
 const d=[u];
 for(let i=0;i<Math.min(old.length,limit);i++)d.push(Math.abs(d[i]-old[i]));
 return d;
}

const K=84,G=3*(13-H),data=[[]],bits=Array.from({length:85},(_,n)=>Array.from({length:14},(_,j)=>j<=H?0n:1n<<BigInt(n*G+3*(j-H-1))));
for(let n=1;n<=K;n++)data.push(step(data.at(-1),actual[n-1],13));
const lowest=m=>m&(-m),W=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
function witness(left,right){
 const seen=new Set(),tape=[];
 function rec(n,d,p,bad,m,parity){
  if(n===K)return bad&&!parity?{m,tape:tape.slice()}:null;
  const i=n+1,obs=data[i],key=n+"|"+p+"|"+Number(bad)+"|"+parity+"|"+String.fromCharCode(...d);if(seen.has(key))return null;
  for(let u=(obs[0]&7)||8;u<=36;u+=8){
   const q=p+2*u,chk=bank.get(i);if(chk&&chk.some(k=>q!==k&&q%k===0))continue;
   const f=step(d,u,D);let difference=0n,ok=true;
   for(let j=1;j<obs.length;j++)if(i!==j+1){
    const x=(f[j]^obs[j])&7;
    if(j<=H){if(x){ok=false;break;}}
    else if(x)difference|=BigInt(x)*bits[i][j];
   }
   if(!ok)continue;
   tape.push(u);const z=rec(i,f,i>=13?0:q,bad||f.at(-1)>1,m|difference,parity^((W(left&difference)&1)|((W(right&difference)&1)<<1)));tape.pop();if(z)return z;
  }
  seen.add(key);return null;
 }
 return rec(0,[],3,false,0n,0);
}

return witness(BigInt("994646472819573284310764496293641680200912301594695434880927953786318994025066751066112"),BigInt("47634829518523903891865963509635804772996658363602095225063041230764384838496870381712911479986078244582609711625882487559355003863876763648"));
})();
if(!lower.valid||!lower.zero||lower.n!==15||upper!==null)throw Error("startup proof failed");
console.log(lower);
```

## Four physical addresses are sharp for two reports

The [four-address packet from Weil's primality-erasure lane](https://github.com/eliottcassidy2000/math/blob/806d3311df4a867121db26fdfad735b808e6678e/research/weil-gilbreath-two-linear-reports-four-physical-bits.md) also works with these **fixed eight wheel predicates**, with no report erasure. Using the same startup replay above, put `a,b,c,d` at the 2's bits of (append, depth) (20,11), (22,13), (25,11), (29,13), respectively, and send `a XOR b XOR c` and `c XOR d`. These two reports touch four bits, rather than the nine-address witness above. A parity report gives one flagged report erasure tolerance.

Four addresses are necessary for two reports with this bank. The [28 full splice witnesses from the raw-bit proof](https://github.com/eliottcassidy2000/math/blob/7e684cd4b2cd96d1bf3bb90866d238d0447ea100/research/gilbreath-eight-color-rows-three-extra-bits-sharp.md) have exactly 12 three-address hitting sets. Their projected discrepancy sets on **each** such support contain all seven nonzero triples, so every rank-at-most-two report map loses at least one. Supports of size at most two are already excluded by the raw observation lower bound. This is a physical-support refinement of the same two-report optimum, not an assertion about a different prime-test menu.

For the four-address upper bound, change the final call in the second replay to:
```js
const at=(xs)=>xs.reduce((m,[n,j,b])=>m|(bits[n][j]<<BigInt(b)),0n);
return witness(at([[20,11,1],[22,13,1],[25,11,1]]),at([[25,11,1],[29,13,1]]));
```

For the support lower bound, construct the difference masks from the 28 linked splices using the same bit numbering as the 15 witnesses here, or use the exact mask list below. The argument does not require any further continuation search.

```js
const masks=["2180582718990264166824546835949582866292359796040848307753737114935415898311203144868215160195836350632827411272118726869534195396378624","76722726396655901160235773310749009115930812532739738760963550655064901619936534725167479044289693448730395665083867187839110566349042210493266132992","76722726396657354873730308037975852302828191875798845877557108120641089731523011001908786129944631367152747569573931538641512789752061678967687479296","76722726396657354873730308037974591433821514030001265581643025925587454233973926462488620105815876291437900655105934353126279558342978473196852871168","1560880231090283371491722450767608121351276090148309432562886773709102729683154643854768681556976861807544739908980193202152621681094564398497792","1560880231090283371491660477006959600325381505562574852203542329402753951527075051767026966414171761433417610770898394835920001312559246696513536","76720385046542693134615798241725175889436742882757108632958159870380566626921189277843254580168729294631675831717663995792148897375533945975549722624","2180582718990243509219606233306346908923710153927993131271841555007955477898712220700802778434046664976335779763794385759967448544575488","1560880231090283370137810104648049342529009759924891451998900821180831675109469973161966162461430743738194644113467965077898044432192713196044288","76720385046542693067029658045440178304899036056715600173215945085810943621397588979666979361992539326641452278533282884512352653214248720881068015616","1560927863557532717148740591573711329555537765270064288894173148647889779046235331228770012453323347118461619154705831072032720665186000992993280","35837761368426151737420263382359981453669995383044140028461028367764584758250594466537836768425043558400","2180582718990264165563687445911415997123974643696982796230537778293651087583952970626863794803733611317472692339117461523385975243276288","1560880231090283371491660477006959600325381505562562336734105802500126753433945414621749331941482708853402987126061136690542464659123337082961920","1560880231090283371491660477006959600325327751073581370470691080113656356617655441244366545602556984950279357603203809160193937836166665604169728","1353850372358948963180297538986813582534218872482045799782951001754529636882344624451773526621525589133865098594178312806858752","2180516172886820671647971423664013604701380900015180772514935708212039742224071836999711144156754939546781643865138163695897820386033664","1560880231090283371491722450767608121351276090148309431544364900107718265536492699986505142370215648934349190308774491046614559007266638573600768","2180516172886820671647971423664013604701397586586338713681710213753091097388216382482635774226665848153248677079366135706032220024078336","1891361231721200012946351113705963100532462618560256441715460935537298754325097587723586824390682090385605331550994432","1353850372989388275898654861802313391715744052365354682072156528081558270542612108122128902784073317539986407016738672573677568","2180516172886820671647971423664013603060940770670194236731964985701989743905175653758644450757943424756987265443866573926671254850371584","1353850372358929722965351433105141339966836406067325487456243919413853757822724929518215561479841623582853266047304007055048704","1560880231090283370137810106539372095508350179912127266020717492023872110299876899638233101391138201692627668379968632685767144398966690246819840","1891361231721200012946301050173018170290259224144822643364561426679027133285598990291098341554208664868331572810481664","76722726396657354873728954203097465465926936128830577156227177363130644819169423207520830433763071112062660255584089648038696130395457737468921511936","1891361231721253766615051523363136470994368206978115416814611205488564858907537538548353167530194651159053108850458624","1353850372358929722965351433105191400953499961446397531211138617320671722292781782850036717000218876371687548165992551232307200"].map(BigInt);
const size=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const supports=new Set();
function go(s,k){
 if(k>3)return;
 const m=masks.filter(v=>!(v&s)).sort((a,b)=>size(a)-size(b))[0];
 if(m===undefined){if(k!==3)throw Error("smaller raw support");supports.add(s);return;}
 for(let t=m;t;t&=t-1n)go(s|(t&-t),k+1);
}
go(0n,0);
if(supports.size!==12||[...supports].some(s=>new Set(masks.map(m=>m&s)).size!==7))throw Error("support census");
```
