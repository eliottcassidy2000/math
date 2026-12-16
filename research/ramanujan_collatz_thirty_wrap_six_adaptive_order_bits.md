# Six adaptive raw parity cells decide lower versus upper in the 30-wrap placement

The [17-cell seven-adaptive bank](https://github.com/eliottcassidy2000/abstract-structures/blob/0d35f5fa6ed08c4ab931039a36cf062ce83ff3cd/concepts/curvature-and-duality/collatz-thirty-wrap-raw-branch-decoder-and-three-strip-veto.md) and [13-fixed plus-rail bank](https://github.com/eliottcassidy2000/abstract-structures/blob/445e014e6887413815b9252becd683d0084d8400/abstract-concepts/collatz-thirty-wrap-merger-side-fixed-thirteen.md) distinguish lower and upper checkpoint order. Here the *same rooted scale placement* admits a decision tree of depth six on each rail, with explicit but different roots and physical cell menus. There are 20 possible hidden orders, one wrong reply, and no rereading. No physical cell in either tree is an all-scale vote. This does not infer descent, assert five is impossible, or give a uniform infinite square-root lift of these particular trees.

The answers are raw parities of least residues of the product. Normalize each column by complementing it iff the known reference table m0 would report 1, then apply the node-specific orientation bit. This uses no hidden-order-dependent calibration. A decision node is [normalized 20-bit word, orientation bit, zero subtree, one subtree]. If the same profile occurs again along a path, take its next distinct cell from the menu. Replay checks every hidden order and every single lie position, including no lie, and checks that the coordinates all lie in one actual square at each root. The hidden scale itself is not reconstructed.

A separate exact scale locator cannot explain the six-read result. With ten scales, even restricting to one possible order at each scale, a depth-q deterministic adaptive strategy correcting one lie has at least q+1 disjoint transcripts per scale, after padding early leaves. Thus 10(q+1)≤2^q is necessary and q=6 fails. A robust locate-first stage alone costs at least seven. The successful trees test the order label directly and only preserve scale information when useful for that label.

```js
const boards=[[373421865,107592,[373421865,712896297,882633513,458290473,388852521,481436457,666604329,1036940073,543159081,1222107945],[[1047740,[[5229,87644]]],[979004,[[5176,104938]]],[835640,[[13587,52469]]],[724160,[[11646,104938],[12143,100643]]],[838896,[[14457,107589]]],[904432,[[15528,104938]]],[13310,[[17592,106134]]],[16124,[[18432,105483]]],[19708,[[19571,105967]]],[118000,[[20704,104938]]],[799564,[[21911,104580],[22514,101779]]],[539852,[[23033,106118]]],[1033010,[[24623,106159]]],[979712,[[25516,106435]]],[213552,[[29183,106597]]],[53488,[[31817,104756]]],[16304,[[38577,106919]]],[32560,[[39142,105967]]],[65076,[[40761,104938]]],[790448,[[42887,106860]]],[249806,[[45137,107550]]],[184268,[[47034,103934]]],[822272,[[49033,105739]]],[996340,[[53439,106723]]],[115650,[[55546,107564]]],[45884,[[68273,106317]]],[986938,[[73571,106589],[74253,105610]]],[462392,[[79697,107341],[81522,104938]]],[868096,[[86043,107315]]],[999172,[[86897,106651]]],[994828,[[90033,103656],[90544,103071],[92343,101063]]],[1011212,[[87549,106597]]],[1032398,[[90666,107085]]],[211936,[[100248,105654],[100932,104938],[101723,104122]]],[786288,[[103907,105854]]],[884488,[[106333,107270]]]],[211936,0,[786288,1,[19708,0,[822272,1,[462392,0,1,[462392,0,1,0]],[1011212,1,[118000,0,1,0],[1032398,1,1,0]]],[32560,0,[835640,1,[213552,0,1,0],0],[211936,0,0,[211936,0,0,1]]]],[13310,0,[249806,0,[724160,1,[724160,1,1,0],0],[835640,1,[45884,0,0,1],[1033010,0,0,1]]],[996340,1,[65076,0,[999172,1,0,1],0],[986938,1,1,[986938,1,1,0]]]]],[799564,1,[994828,1,[16304,0,[835640,1,[539852,1,1,0],[979712,1,1,0]],[994828,1,1,[994828,1,1,0]]],[838896,0,[994828,1,[994828,1,1,0],0],[1047740,1,[799564,1,0,1],0]]],[16124,0,[115650,0,[979004,1,1,[184268,1,1,0]],[868096,0,[884488,0,1,0],0]],[790448,0,[904432,0,[53488,0,1,0],[16304,0,0,1]],[211936,1,1,[211936,1,1,0]]]]]]],[372232395,107420,[372232395,710625483,879822027,456830667,387613899,479902923,664480971,1033637067,541428939,1218215115],[[1047740,[[5036,90713]]],[835640,[[7092,100201]]],[225340,[[12270,84241]]],[724160,[[12065,100971],[12874,94626]]],[838896,[[14434,107417]]],[904432,[[15134,107327]]],[1035488,[[16397,107315],[17112,102831]]],[13310,[[17424,106816]]],[16380,[[17871,107415]]],[11516,[[18627,107019]]],[118000,[[20212,107150]]],[799502,[[21105,105823]]],[799564,[[21384,106816],[21974,103948]]],[1033010,[[25289,103034]]],[180464,[[30268,107327]]],[32560,[[40710,101561]]],[65076,[[39853,106987]]],[790448,[[42768,106816]]],[249806,[[45059,107393]]],[822272,[[48384,106816],[49181,105085]]],[996340,[[53114,107034]]],[115650,[[55583,107150]]],[1028848,[[57968,106987]]],[852220,[[80763,87151]]],[64316,[[67392,106816]]],[45884,[[68820,105136]]],[64256,[[71640,107181]]],[986938,[[75289,103825],[75326,103774]]],[462392,[[79671,107034],[79706,106987]]],[999172,[[87901,105097]]],[994828,[[86926,107019],[91248,101950]]],[1043980,[[87847,105897]]],[705532,[[91972,105964]]],[211936,[[98382,107315],[98505,107181],[98751,106914]]],[786288,[[102802,106651]]],[884488,[[106228,107034]]]],[211936,0,[786288,1,[32560,0,[822272,1,[462392,0,1,[462392,0,1,0]],[904432,1,[822272,1,1,0],[986938,1,1,0]]],[11516,0,[225340,0,[1028848,1,1,0],0],[211936,0,0,[211936,1,1,0]]]],[13310,0,[249806,0,[724160,1,[724160,1,1,0],0],[835640,1,[45884,0,0,1],[1033010,0,0,1]]],[996340,1,[65076,0,[999172,1,0,1],0],[986938,1,1,[986938,1,1,0]]]]],[1043980,1,[16380,0,[705532,1,[118000,0,1,[884488,0,1,0]],[115650,0,[852220,1,0,1],0]],[64256,0,[884488,0,[799564,0,1,0],[64316,0,0,1]],[994828,1,1,[994828,1,1,0]]]],[799564,0,[790448,0,[1047740,1,[180464,1,1,0],[799502,0,0,1]],[1035488,1,1,[1035488,0,0,1]]],[838896,0,[994828,1,[994828,1,1,0],0],[1047740,1,[799564,1,0,1],0]]]]]]];
const all=(1<<20)-1, normalize=m=>(m&1)?m^all:m;
for(const [M,R,orders,coords,tree] of boards){
 const rail=orders[0]%1536, D=new Map(coords);
 if(Math.min(...orders)!==M||![297,1227].includes(rail)||
 orders.some(m=>m%1536!==rail)||new Set(orders).size!==10)
   throw Error('merger rail');
 const tables=orders.flatMap(m=>[m,m+12]), seen=new Set();
 for(const [mask,cells] of coords)for(const [x,y] of cells){
   const P=x*y;
   if(x<1||y<1||x>R||y>R||P>=31*M||seen.has(P))
      throw Error('not a fresh product in the common square');
   seen.add(P);
   const raw=tables.reduce((s,m,i)=>s|((P%m&1)<<i),0);
   if(normalize(raw)!==mask)throw Error('wrong physical parity support');
   if(mask===699050||mask===349525)throw Error('unexpected universal vote');
 }
 for(let h=0;h<20;h++)for(let fault=-1;fault<6;fault++){
    let p=tree,k=0;
    const used=new Map();
    while(Array.isArray(p)){
      const [m,s,z,o]=p,n=used.get(m)??0;
      if(!D.get(m)?.[n])throw Error('needs reread');
      used.set(m,n+1);
      const bit=(m>>h&1)^s^(k++===fault);
      p=bit?o:z;
    }
    if(k>6||p!==(h&1))throw Error('decoder');
 }
 console.log({rail,M,R,products:seen.size});
}
```
