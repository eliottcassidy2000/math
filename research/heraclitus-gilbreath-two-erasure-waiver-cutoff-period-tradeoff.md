# Smallest cutoff can multiply a two-erasure guard period by more than 10^65

This is an independent replay of [Euclid's unrestricted minimum-product frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/92a984f045276bbfba33a0d8fe5aaa98a310930c/abstract-concepts/gilbreath-two-erasure-arbitrary-waiver-frontier.md) and extends [Weil's one-waiver comparison](https://github.com/eliottcassidy2000/math/blob/68bee1783a80312a130e31a94ecef23d98ec9688/research/weil-gilbreath-two-erasure-one-waiver-minimum-period.md). It keeps **two objectives** separate for each waiver budget. The entries below are smallest possible prime cutoff / report count of the cheapest product at that cutoff (report count of the cheapest product without a cutoff constraint).

| Start | one waiver | two | three | four | five | six |
|---:|---:|---:|---:|---:|---:|---:|
| 456792191 | 152264093 / 35 (35) | 152264089 / 28 (25) | 15751457 / 42 (24) | 10663 / 26 (23) | 1481 / 25 (22) | 389 / 21 (21) |
| 4771759919 | 954351991 / 45 (35) | 227226667 / 29 (26) | 39409 / 24 (24) | 2687 / 23 (21) | 1103 / 22 (20) | 587 / 19 (19) |
| 591027781433 | 84432540217 / 42 (42) | 65669753497 / 41 (30) | 446733017 / 29 (28) | 334177 / 26 (26) | 35069 / 25 (25) | 34319 / 24 (24) |
| 1311466727 | 62450797 / 42 (31) | 4093 / 26 (26) | 3407 / 25 (22) | 2693 / 24 (20) | 1201 / 23 (19) | 269 / 19 (18) |
| 5658477233 | 808353899 / 30 (25) | 17839 / 20 (20) | 5927 / 19 (18) | 1987 / 17 (17) | 787 / 16 (16) | 293 / 16 (14) |
| 4034348767 | 1344782927 / 25 (25) | 448260979 / 21 (18) | 53629 / 19 (16) | 25759 / 18 (15) | 6011 / 17 (14) | 5297 / 16 (13) |

The largest separation in this table is at 456,792,191 with three waivers. The unrestricted cheapest bank takes 24 reports, largest 152,264,089. The cheapest bank constrained to the smallest cutoff 15,751,457 takes **42** reports. Its period is **more than 10^65 times larger** (about 2.89325×10^65), verified by integer comparison. With two waivers the corresponding constrained count was only 28: loosening the waiver can increase the *report count at the new minimum cutoff*.

## The cutoff is an order statistic, not an optimization over banks

Let Q_h be the named divisor list at hole h. To tolerate e erased reports and leave at most w unresolved holes, the least possible cutoff is the maximum, over all choices of w+1 holes, of the (e+1)-st smallest distinct prime in their union of lists. Treat a missing order statistic as infinity. Indeed selecting every prime up to the cutoff can only help feasibility, and an erasure can hide all those holes iff their union of reports up to the cutoff has size at most e. Thus only the first e+1 primes of each individual list are needed to find the minimum cutoff. For the two-erasure calculation one need not enumerate hole subsets: scan the candidate cutoffs, using binary search and a direct count under each erasure pair. The failing pair just below the threshold gives a lower certificate by naming w+1 missing holes. At the largest separation, deleting 3 and 29 below the threshold hides offsets +58, +62, +76, +88. Their third smallest distinct reporter is 15,751,457.

## Exact product at a prescribed cutoff

Filter the divisor lists first. Enumerate only the primes shared between holes and their singleton-hole counts. For fixed shared choices, let z be the number of wholly unreported holes and c=w−z. With residual singleton counts s_p on shared p, a shared doublet {p,q} can stay unbacked on at most c−s_p−s_q holes. Buy the cheapest private backups in that bucket for the excess. Among holes with only p shared, decide exactly s_p to leave singly reported. The rest buy one private reporter if s_p<c, and two if s_p=c; omit the most expensive such backups first. At holes with no shared reporter, a dynamic program tracks exact z and private singleton count capped at two, with the cheapest private zero/single/double status (triple instead of double if c=0). Private doublets are unique and cannot include any singleton reporter; a mixed doublet can only collide with a singleton at its shared prime. Finally the sum of the two largest singleton multiplicities (including private multiplicities of one) must not exceed c. These conditions are necessary and sufficient, since three reports survive any two report erasures. The replay independently tries every erased pair on returned witnesses and matches 450 small synthetic budget cases against exhaustive search.

This is about exact divisor certificates on six already known prime windows, not about finding longer prime runs.

### Compact replay on the pinned divisor ledgers

The ledgers are just the six checked divisor lists from the primary fixed-start source above. They are included so the replay does not need to recompute them.

~~~js
const W=[{"n":456792191,"H":[2,4,6,10,12,14,16,22,24,26,28,32,34,36,40,42,44,46,52,54,56,58,62,64,66,68,70,74,76,78,80,82,84,88,90],"Q":[[11,13,17,41,4583],[3,5,29,37,101,281],[389,1174273],[3,47,1079887],[7,71,127,7237],[5,19,4808339],[3,193,788933],[3,23,53,124909],[5,11,8305313],[7,61,113,9467],[3,13,59,66173],[31,14735233],[3,5,43,139,1019],[17,383,70157],[3,7,439,49549],[89,5132497],[5,1481,61687],[3,11,353,4357],[3,19,83,96553],[5,7,13,317,3167],[331,587,2351],[3,152264083],[29,15751457],[3,5,2699,3761],[10663,42839],[7,11,23,36847],[3,17,167,53633],[5,67,1363559],[3,152264089],[37,2659,4643],[13,1129,31123],[3,7,7250671],[5,41,613,727],[3,152264093],[11,19,283,7723]]},{"n":4771759919,"H":[2,4,6,8,10,14,16,18,22,26,28,30,32,34,36,40,44,46,48,52,56,58,60,62,64,66,70,74,76,78,82,84,86,88,90],"Q":[[19,251145259],[3,7,43,587149],[5,337,487,1163],[11,433796357],[3,23,47,1471403],[59,607,133241],[3,5,5501,57829],[7,17,40098823],[3,13,761,53593],[5,37,1831,14087],[3,39409,40361],[11,41,10580399],[7,127,463,11593],[3,61,1019,25589],[5,954351991],[3,19,1879,14851],[29,163,227,4447],[3,5,7,45445333],[13,11717,31327],[3,11,17,31,53,167],[5,23,73,79,1439],[3,71,829727],[7,681679997],[587,1787,4549],[3,179,8885959],[5,193,563,8783],[3,1590586663],[7,11,13,61909],[3,5,1103,96137],[19,239,1050817],[3,103,15442589],[2687,1775869],[5,17,137,409769],[3,7,227226667],[43,89,1246867]]},{"n":591027781433,"H":[2,4,6,8,10,12,16,18,20,22,24,28,30,32,34,40,42,44,46,50,52,54,58,60,62,64,70,72,74,76,80,82,84,86,88,92,94,96,98,100,102,106,108],"Q":[[5,7,13,1298962157],[3,113,64572029],[334177,1768607],[19,829,2909,12899],[3,11,2837,6312983],[5,17,41897,165961],[3,7,23,907,1349129],[37,4229,3777187],[11027,53598239],[3,5,31,423675829],[67,1201,1511,4861],[3,13,43,4919,71647],[7,41,211,9759859],[5,11,10745959663],[3,73,317,8513429],[3,65669753497],[5,53,59,751,10067],[7,84432540211],[3,17,19,181,3369811],[29,20380268327],[3,5,39401852099],[11,13,11617,355777],[3,7,446733017],[127,509,2113,4327],[5,23,5139372013],[3,5521,35683619],[3,103,311,1777,3461],[5,7,13967,1209029],[47,8111,1550371],[3,11,677,8818283],[13,17,101,443,59771],[3,5,198469,198529],[19,31,79,3547,3581],[7,84432540217],[3,71,857,3237781],[5,37,61,109,96097],[3,35069,1872587],[34319,17221591],[11,197,272740093],[3,7,271,103853063],[5,83,1424163329],[3,13,15154558501],[23,29,5419,163517]]},{"n":1311466727,"H":[2,4,8,10,12,14,16,18,22,24,28,34,36,38,40,46,48,50,52,54,56,58,64,66,68,70,76,78,80,82,84,86,88],"Q":[[269,4875341],[3,3407,128311],[5,19,13804913],[3,7,62450797],[11,23,29,37,4831],[13,229,601,733],[3,145718527],[5,109,1447,1663],[3,31,277,50909],[7,17,11020729],[3,5,61,79,18143],[3,11,43,103,997],[2693,486991],[5,7,37470479],[3,13,33627353],[3,19,71,541,599],[5,52458671],[67,1231,15901],[3,7,1201,17333],[4093,320417],[11,421,283193],[3,5,17,23,311,719],[3,223,1097,1787],[7,13,107,367],[5,41,6397399],[3,29,5024777],[3,47,1109,8387],[5,11,23844851],[7,131,139,10289],[3,59,173,42829],[19,31,241,9239],[37,113,181,1733],[3,5,83,117043]]},{"n":5658477233,"H":[2,4,8,10,12,16,18,20,22,28,30,32,34,38,40,42,46,48,50,52,58,60,62,64],"Q":[[5,1131695447],[3,7,293,102181],[199,887,32057],[3,239,709,11131],[5,29,39023981],[3,97,19444939],[7,17,47,73,13859],[11,13,127,173,1801],[3,5,107,193,6089],[3,419,4501573],[1987,2847749],[5,7,5927,27277],[3,19,99271531],[787,7189933],[3,23,71,131,2939],[5,11,31,83,727],[3,7,13,20727023],[41,138011641],[17839,317197],[3,5,17,43,516049],[3,2707,77419],[7,808353899],[5,67,179,197,479],[3,11,347,494147]]},{"n":4034348767,"H":[2,4,6,8,14,16,18,20,24,26,28,32,34,36,38,44,46,48,50,54,56,58,62,64,66,68],"Q":[[3,11,122252993],[6011,671161],[7,13,31,157,9109],[3,5,29,68699],[3,1344782927],[53629,75227],[5,806869757],[3,7,23,59,67,2113],[11,41,929,9629],[3,19,4241,5563],[5,17,43,191,5779],[3,13,103444841],[7,82333649],[577,6991939],[3,5,103,2611229],[3,448260979],[11,5297,69239],[5,7,331,348239],[3,53,1531,16573],[25759,156619],[3,47,28612403],[5,13,97,127973],[3,7,17,1255633],[19,212334149],[23,29,6048499],[3,5,11,31,37,21317]]}];
function solve(Q,w){
 const P=[...new Set(Q.flat())],S=P.filter(p=>Q.filter(K=>K.includes(p)).length>1), PS=new Set(S),priv=Q.map(K=>K.filter(p=>!PS.has(p)).sort((a,b)=>a-b));let best=null;
 const buy=(i,k)=>priv[i].length<k?null:priv[i].slice(0,k);
 const price=K=>K.reduce((a,p)=>a*BigInt(p),1n);
 for(let mask=0;mask<2**S.length;mask++){
  const H=S.filter((_,j)=>(mask>>j)&1), hp=price(H)*2n, I=Q.map(K=>K.filter(p=>H.includes(p)).sort((a,b)=>a-b)), Z=[],G=new Map(),D=new Map();
  I.forEach((K,i)=>{if(!K.length)Z.push(i);const M=K.length===1?G:K.length===2?D:null;if(M){const k=K.join(','),g=M.get(k)||[K,[]];g[1].push(i);M.set(k,g);}});
  const gg=[...G.values()],dd=[...D.values()].map(([K,I])=>[K,I,I.map(i=>priv[i][0]).filter(Boolean).sort((a,b)=>a-b)]);
  for(let z=0;z<=Math.min(w,Z.length);z++){
   const c=w-z;
   let dp=new Map([[0,[1n,[]]]]);
   for(const i of Z){
    const next=new Map,s=buy(i,1),q=buy(i,c?2:3);
    function put(k,[v,R],A){if(!A)return;v*=price(A);if(!next.has(k)||v<next.get(k)[0])next.set(k,[v,R.concat(A)]);}
    for(const [k,B] of dp){if((k>>2)<z)put(k+4,B,[]);if(c)put((k&~3)+Math.min(2,(k&3)+1),B,s);put(k,B,q);}
    dp=next;
   }
   if(![0,1,2].some(m=>dp.has(4*z+m)))continue;
   const sc=new Map, opts=gg.map(([[p],J])=>Array.from({length:Math.min(c,J.length)+1},(_,s)=>{
    const V=J.map(i=>buy(i,s===c?2:1)).filter(Boolean).sort((A,B)=>price(A)<price(B)?-1:1).slice(0,J.length-s);
    return V.length===J.length-s?[price(V.flat()),V.flat()]:null;
   }));
   function go(j,a,b,v,R){
    if(best&&hp*v>=best.v)return;
    if(j<gg.length){const p=gg[j][0][0];for(let x=0;x<opts[j].length;x++){
     const B=opts[j][x],A=Math.max(a,x),C=Math.max(b,Math.min(a,x));if(!B||A+C>c)continue;
     sc.set(p,x);go(j+1,A,C,v*B[0],R.concat(B[1]));}sc.delete(p);return;}
    for(const [[p,q],J,C] of dd){
     const m=Math.max(0,J.length-c+(sc.get(p)||0)+(sc.get(q)||0));
     if(m>C.length)return;const X=C.slice(0,m);v*=price(X);R=R.concat(X);
    }
    for(let s=0;s<=2;s++){
     const B=dp.get(4*z+s),X=[a,b,...Array(s).fill(1)].sort((a,b)=>b-a);
     if(!B||X[0]+X[1]>c)continue;
     const v2=hp*v*B[0];if(!best||v2<best.v)best={v:v2,P:H.concat(R,B[1]).sort((a,b)=>a-b),z};
    }
   }
   go(0,0,0,1n,[]);
  }
 }
 if(!best)return null;
 const U=[0,-1,...best.P],V=Q.map(K=>K.filter(p=>best.P.includes(p)));let mx=0;
 for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++)mx=Math.max(mx,V.filter(K=>K.every(p=>p===U[i]||p===U[j])).length);
 if(mx>w||new Set(best.P).size!==best.P.length)throw Error('bad bank');
 return {product:String(best.v),P:best.P,z:best.z,mx,size:best.P.length,cut:best.P.at(-1)||1};
}
function bad(Q,C,w){
 const K=Q.map(a=>a.filter(p=>p<=C)), T=[0,-1,...new Set(K.flat())];
 for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++){const H=K.flatMap((L,k)=>L.every(p=>p===T[i]||p===T[j])?[k]:[]);if(H.length>w)return {E:[T[i],T[j]],H:H.slice(0,w+1)};}return null;
}
function cutoff(Q,w){const P=[1,...new Set(Q.flatMap(L=>L.slice(0,3)))].sort((a,b)=>a-b);let l=0,h=P.length-1;if(bad(Q,P[h],w))return null;while(l<h){const m=(l+h)>>1;if(bad(Q,P[m],w))l=m+1;else h=m;}
const C=P[l],B=l?bad(Q,C-1,w):null;
if(l&&(!B||[...new Set(B.H.flatMap(i=>Q[i]))].sort((a,b)=>a-b)[2]!==C))throw Error('witness');
return {C,B};
}

const expected=[[[152264093,35,"24798184523135199989450674076941389193029181092583878757214591730876253533910634949299311688944642468290"],[152264089,28,"624953355622982652508000607377023012778932672184550928081890370"],[15751457,42,"28225707010559490178446999124452233920456891058534380796640193377934631389628137868201277076358112574642809842247513270"],[10663,26,"26955826011945709941866529548725442003843889510"],[1481,25,"2527977680947736091331382307861337522633770"],[389,21,"394625525992681144399312266702510"]],[[954351991,45,"2456732735929162473831258267676746247676199442172779571725533826502569655752304576883048316545055448783962847943496732260980559732946514680096626334170"],[227226667,29,"481001114474613102918440343520846905043225276677643520909456365230"],[39409,24,"6563716970526845163043603677605286934613554110"],[2687,23,"166553756008192168363663215955880304869790"],[1103,22,"61985022704946843455029109027123299170"],[587,19,"1851439948564930513007405817630"]],[[84432540217,42,"1231913467176538811739177920386582113974040646721736923416907578347733488783600424994485427793935008904995574684757377605171709479063047305070"],[65669753497,41,"2110546119921149712254673073247441286994420545365199137269856206183897985002687476841569551708718720318128684326318330039520901842490"],[446733017,29,"18856081058850899672142948959802373886178324077241937216534144759590"],[334177,26,"2581422354256302816984078324083354381015190026887945770"],[35069,25,"7724715807061236461468258809203967900289936252010"],[34319,24,"220271915568200874318294186010549713430378290"]],[[62450797,42,"62001035625986812588577514416145550737562060101952041725253570527036708466655744652424427396809796190131404036131102994930"],[4093,26,"46344849968903319088217082952105605342822281881410"],[3407,25,"11322953816003742753045952345982312568488219370"],[2693,24,"339448553305553634079463303424652082407530"],[1201,23,"126048478761809741581679652218585994210"],[269,19,"97783181937173454742665915270"]],[[808353899,30,"228966499246991541054310378858824426612522034820330659425268302718122080052705516102039257070"],[17839,20,"15376070813091177070411402374922987937370"],[5927,19,"861935692196377435417422634392229830"],[1987,17,"53721939314509105670363803470"],[787,16,"27036708260950732597062810"],[293,16,"2570493189414702573291270"]],[[1344782927,25,"1127589844936975231940072989053249309217956615613109949440984551596092845617666767095823670210"],[448260979,21,"1086893298479985755377005239549428805940046163973990"],[53629,19,"7325343289182881690730685943091262941510"],[25759,18,"136592949508342159852517964964688190"],[6011,17,"5302727183056103103867307153410"],[5297,16,"882170551165547014451390310"]]];
for(let i=0;i<W.length;i++)for(let j=1;j<=6;j++){
 const {n,H,Q}=W[i],{C,B}=cutoff(Q,j), a=solve(Q.map(L=>L.filter(p=>p<=C)),j),[D,m,v]=expected[i][j-1];
 if(C!==D||a.size!==m||a.product!==v||a.cut!==C)throw Error("frontier");
 console.log(n,j,C,a.size,B.H.map(k=>H[k]));
}
const pair=expected[0][2],u=solve(W[0].Q,3);
if(BigInt(pair[2])<=10n**65n*BigInt(u.product))throw Error("period ratio");
~~~
