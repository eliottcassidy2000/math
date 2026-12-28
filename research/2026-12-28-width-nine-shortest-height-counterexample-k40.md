# Shortest named reverse word does not minimize physical height: exact counterexample at forty joins

2026-12-28. This answers the question raised by the exact K=2,3,4 minima in the width-nine six-consecutive-start grammar. **The conjecture that shortest duration always attains the least positive terminal height is false, and it fails for infinitely many K.** This is not a counterexample to ordinary Collatz; all relevant actual orbits terminate.

Use the [literal eleven-shape exit grammar](https://github.com/eliottcassidy2000/math/commit/80403a7ed16ff3606d51cecfdeb759c86065dfae), [named permutation receipt](https://github.com/eliottcassidy2000/math/commit/5cfd659f002e16406d3806e5a7c7b8018d0d8eac), and [sharp four-clock decoder](https://github.com/eliottcassidy2000/math/commit/11e25eb647f5c42bc95a2430178a259e8aee542d). M=2187,D=2048. Each return means eleven shortcut steps, seven odd shortcuts in each of the three rails (18 ordinary steps), retaining three distinct values within width nine.

## 1. All exact four-spacing successors are unique, including transient ones

Rebuild the full decorated subset transducer. It has 8731 states including empty, 52346 edges, and 4983 marks. Of its marked edges 1358 are six-start residue 2034 (the only repeatedly joining branch; [residue 1912 is globally unique](https://github.com/eliottcassidy2000/math/commit/11e25eb647f5c42bc95a2430178a259e8aee542d)).

Starting at the target subset of EACH of these 1358 edges, enumerate all words through length four, stopping at another mark with the exact same named rank code. **Every one has exactly one such word, of length four; no shorter word exists.** This extends the earlier recurrent gap certificate to the transient bank as well. The 1358-edge functional graph of four-gap successors has six fixed points (one per code) and no other cycles. Maximum transient is 15 gaps. Counts of marks at distances 0,...,15 to the fixed point:
\[
6,18,18,18,36,36,36,54,54,90,108,144,180,252,277,31.
\]
Thus for K≥2 a same-named K-way join needs duration at least 4K−3, and equality determines the ENTIRE word uniquely: the first 2034 mark must be the first digit from singleton terminal shape039, namely 1390, and every later mark must be its unique four-gap continuation. No competing shortest candidate is hidden in another terminal shape or rank code.

The first 16 marks lead to the reset edge at duration 61. The exact shortest-prefix word is:
1390, 139, 806, 1353, 658, 1733, 491, 1177, 621, 1835, 732, 1557, 1140, 306, 1390, 167, 1937, 1242, 278, 1242, 964, 269, 1492, 408, 130, 1622, 797, 1900, 1761, 1205, 380, 1483, 1344, 788, 2150, 1205, 1066, 510, 1872, 927, 788, 232, 1594, 649, 510, 2141, 1455, 510, 371, 2002, 1316, 371, 232, 1863, 1177, 232, 93, 1724, 1038, 93, 2141.
After this prefix, append as many copies as needed of the common loop w=(1724,1038,93,2141), with a mark on the last digit of each loop. The code throughout is 002211, terminal tuple (Y,Y,Y+9,Y+9,Y+3,Y+3).

## 2. One longer word beats the unique shortest word at K=40

For digits d_0,...,d_(h−1), define P(v)=Σ d_i M^i D^(h−1−i). The terminal congruence is D^h Y≡P(v) mod M^h. For a finite prefix v followed by infinite periodic loop w of length four the rational address is
\[
R=A/B=P(v)/D^{|v|}+(M/D)^{|v|}P(w)/(D^4-M^4),
\]
reduced with B>0 and gcd(B,M)=1. Each truncation of length L in the family imposes BY−A≡0 mod M^L. The least nonnegative representative is
\[
Y=(A+u M^L)/B,\qquad u\equiv-A(M^L)^{-1}\pmod B,\ 0\le u<B
\]
once L is sufficiently large (here verified literally).

The shortest family has A_0=-515675737109264, B_0=5284606410545. A competing family changes just one intermark gap: after the twelfth mark, take a gap of five rather than four. The alternative exact prefix up through its nineteenth mark is
1390, 139, 806, 1353, 658, 1733, 491, 1177, 621, 1835, 732, 1557, 1140, 306, 1390, 167, 1937, 1242, 278, 1242, 964, 269, 1492, 408, 130, 1622, 797, 1900, 1761, 1205, 380, 1483, 1344, 788, 2150, 1205, 1066, 510, 1872, 927, 788, 232, 1594, 649, 510, 649, 1695, 1066, 1629, 1066, 510, 1872, 927, 788, 232, 1594, 649, 510, 2141, 1455, 510, 371, 2002, 1316, 371, 232, 1863, 1177, 232, 93, 1724, 1038, 93, 2141.
It then uses the SAME loop (1724,1038,93,2141). The longer first family has length 4K−2, exactly one digit longer than optimal duration. Its rational address is computed by the same short formula, and its reduced constants are:
\[
A_1=-270860276924622550031279080180221906263240302599878242858078915957416364378730676525632535584239600339134199084660646369764272670162122103560796502693533041340747531563743145371,\qquad
B_1=1188749433956615332225771382095045874260768842961041094202220781995382455388444419259560602207964836178074344623682428976615651520199954842761989959994599751405838351330181120.
\]

At K=40, L_0=157 and L_1=158. Exact residues:
\[
u_0=5037003451542,\qquad
u_1=317214129212180391753041765480239506216581948621782916185227318484983562991988930390271633367458815176737596250925387791216218097762426878253044615179209326390767106213059.
\]
Cross multiplication of the resulting integers proves Y_1/Y_0<613/1000 (approximately 0.6122818446). Both are 1742-bit integers. Their exact values:
* Shortest Y_0 = 216480378261022743030247274931799943023966262319530790115500989291936451472417243314607820429606218061225203958259305036316044460558793507407888593546564047606787038291923925635987291283854492030886488786210213691569451803704664545167297209172953265438018445748059188025901445227307606406246049908825203352859166001734291373142804981406813483470005228253954206418277892672368805291667362057435208353745445478314739347265698034279677741418070031344048086758806452092968088190255389226680665291652432184395451585139625397535650
* One-extra-digit Y_1 = 132547005323783776072132105246290239171136271841768103245622371092135305784221634512104182652615080936951268253672220403906065587204460898978406735646512203683007972304816667295300202082785153536770031530541566028802900483475200998351528401312994521221446930738919191368362062869182387912386960407875416942237741415250743541892124830567031183191480164741087963044319228899212851207018894497873102912194845565115017901095738544154290105815555382581631796914795397670619293253022546998141849161371002865404234162712853646430247

The 157-digit family is the unique duration minimizer; the 158-digit family physically beats it. No claim is made that K=40 is the first counterexample over all possible excess lengths, or that this longer word is the global height minimizer at K=40.

## 3. Literal physical replay

Independent reverse-rail replay at these exact Y values, using the incoming affine edge x=(D y−C)/M with literal divisibility, positive x and transported permutations, gives exactly forty marks of code002211 each, no marks of other codes.

* Shortest durations: 1, 5, 9, 13, 17, 21, 25, 29, 33, 37, 41, 45, 49, 53, 57, 61, 65, 69, 73, 77, 81, 85, 89, 93, 97, 101, 105, 109, 113, 117, 121, 125, 129, 133, 137, 141, 145, 149, 153, 157.
* Alternative durations: 1, 5, 9, 13, 17, 21, 25, 29, 33, 37, 41, 45, 50, 54, 58, 62, 66, 70, 74, 78, 82, 86, 90, 94, 98, 102, 106, 110, 114, 118, 122, 126, 130, 134, 138, 142, 146, 150, 154, 158.
* The alternative's late mark after duration45 is at 50 instead of49; the remaining marks have gap four.
* Every one of the 80 six-consecutive-start seeds was replayed individually through its prescribed blocks, all six ordinary rails having the required seven odd shortcuts and maintaining the width-nine three-rail condition. All reach the same named tuple in their respective family.
* Ordinary stopping times of terminal (Y,Y+3,Y+9): shortest (11888,11738,11738); alternative (12580,12580,12580). Each start's stopping times add 18 times its own duration. No finite witness is a nonterminating positive orbit.

In particular both terminal residues used above really are physical positive lifts, not merely syntactically valid addresses. Since Y_0 is the least nonnegative representative and already positive, no positive terminal on its shorter word is smaller.

## 4. Infinitely many counterexamples

The coefficient u(K) above evolves modulo its fixed denominator by multiplication with (M⁴)^−1. Since gcd(M,B_0B_1)=1, both sequences are periodic in K. Let Q be the least common multiple of the orders of M⁴ in the two unit groups. For all K=40+jQ the two u values are identical to the K=40 values. Write the exact inequality as
\[
Y_1-Y_0=M^{4K-3}(M u_1/B_1-u_0/B_0)+(A_1/B_1-A_0/B_0).
\]
The coefficient of the growing power is strictly negative (the exact cross product, not rounding); hence every sufficiently large K in this arithmetic progression gives a smaller terminal height for the extra digit. Positivity holds for both: the reference floor iterations satisfy z_L≥(D/M)^L Y−M/(M−D), which grows like D^L u/B, and all decorated carries are bounded by 92 in absolute value; the final inverse affine mark likewise has positive input for sufficiently large L. Thus the failure is infinite, not an isolated exceptional seed.

A weaker all-word fence survives. For exact K marks with excess e over 4K−3, at most e of the K−1 gaps can exceed four. One of the consecutive four-gap runs has length at least floor((K−1−e)/(e+1)); after at most 15 gaps this run sits on the same fixed four-loop. Its literal terminal reference z is nonnegative and obeys the periodic rational congruence with fixed negative address, so z≥(M^(4r)+A_*)/B_* where r is the remaining number of exact four-gaps. As z≤Y, every bounded-excess family still has an exponential height lower bound (coefficient 4/(e+1) in the worst case). This does not rescue the false shortest-height minimization.

## 5. First-drop filter for BOTH seed cylinders

The prior interval-index argument applies generally to affine lifts. Here there is a simpler structural answer: every original six-start expanding seed already descends below its own starting height before the first block finishes, independently of the nonnegative dyadic lift k. For seed c+2048k, ordinary first-drop vectors for the two legal residues:
* 1912: (1,3,1,13,1,3), first-drop slope ratios (1/2,3/4,1/2,243/256,1/2,3/4).
* 2034: (1,6,1,3,1,8), first-drop slope ratios (1/2,9/16,1/2,3/4,1/2,27/32).

The finite base representative has the displayed strict drops, and all earlier prefix slopes are ≥1. Parities through each first drop are fixed by residue modulo 2048 (at most eleven even ordinary steps are needed). Thus affine slopes guarantee the same first drop on the ENTIRE nonnegative lift cylinder. No first-drop filter can turn a long ascent in this grammar into a failure of ordinary first descent. This extends the first-founder observation to both branches and all their higher lifts.

## 6. Reproducible decoder certificate and search

The graph construction is deterministic and uses only the literal shortcut map. The following executable JS snippet rebuilds the 55 forward edges, all decorated reverse states and 2034 mark edges, and verifies the exact global four-spacing certificate, including all transient edges. It does not enumerate residue classes up to the enormous terminal heights.

~~~js
const M=2187,D=2048,sh=["026","039","046","037","059","069","047","035","036","068","079"];
const mod=(a,m)=>((a%m)+m)%m;
let incoming=Array.from({length:11},()=>[]);
for(let i=0;i<11;i++)for(let c=0;c<D;c++){
  let a=sh[i].split("").map(Number).map(s=>s+c),r=[0,0,0];
  for(let k=0;k<11;k++)a=a.map((x,j)=>{
    if(x%2){r[j]++;return(3*x+1)/2}return x/2
  });
  if(r.some(v=>v!==7)||new Set(a).size!==3)continue;
  let y=Math.min(...a),b=[...a].sort((x,y)=>x-y),
      j=sh.indexOf(b.map(v=>v-y).join(""));
  if(j>=0)incoming[j].push({i,C:D*y-M*c,
    p:a.map(v=>b.indexOf(v)).join("")});
}
let states=[],map=new Map(),rows=[],roots=[],marks=[];
function intern(a){
  let k=a.map(t=>t.join(",")).sort().join(";");
  if(!map.has(k)){
    map.set(k,states.length);
    states.push(k?k.split(";").map(s=>{
      let [j,d,p]=s.split(",");return [+j,+d,p]
    }):[]);
  }return map.get(k);
}
for(let j=0;j<11;j++)roots.push(intern([[j,0,"012"]]));
let allMarks=0;
for(let i=0;i<states.length;i++){
  let group=new Map();
  for(let[j,delta,pi]of states[i]){
    for(let e of incoming[j]){
      let d=mod(e.C-D*delta,M);
      if(!group.has(d))group.set(d,{a:[],m:null});
      group.get(d).a.push([e.i,(d+D*delta-e.C)/M,
        e.p.split("").map(v=>pi[+v]).join("")]);
    }
    if(j===0||j===1){
      let C=j===0?D*2045-M*1912:D*2177-M*2034,
          d=mod(C-D*delta,M),
          code=(j===0?"202122":"002211").split("").map(v=>pi[+v]).join("");
      if(!group.has(d))group.set(d,{a:[],m:null});
      if(group.get(d).m)throw Error("multiple marks");
      group.get(d).m={j,code,delta,C};
    }
  }
  let row=[];
  for(let[d,g]of group){
    let a=[...new Map(g.a.map(t=>[t.join(","),t])).values()],
        to=intern(a),e={from:i,to,d,m:g.m};
    if(g.m)allMarks++;
    if(g.m?.j===1)marks.push(e);
    row.push(e);
  }rows.push(row);
}
let byKey=new Map(marks.map((e,i)=>[e.from+","+e.d,i]));
function nextHits(v,code,bound){
  let out=[];
  function visit(v,w){
    if(w.length>=bound)return;
    for(let f of rows[v]){
      let a=[...w,f.d];
      if(f.m?.j===1&&f.m.code===code)
        out.push({i:byKey.get(f.from+","+f.d),w:a});
      else visit(f.to,a);
    }
  }visit(v,[]);return out;
}
let adj=marks.map(e=>nextHits(e.to,e.m.code,4));
if(adj.some(a=>a.length!==1||a[0].w.length!==4))
  throw Error("spacing failed");
let counts=Array(16).fill(0),fixed=0;
for(let i=0;i<marks.length;i++){
  let seen=new Map(),p=i,k=0;
  while(!seen.has(p)){seen.set(p,k++);p=adj[p][0].i;}
  if(k-seen.get(p)!==1)throw Error("nontrivial cycle");
  counts[seen.get(p)]++;
}
console.log(states.length,rows.reduce((s,r)=>s+r.length,0),allMarks,marks.length,counts);
~~~

Search details: from all eleven root shapes and six codes, consider first marks at duration2 followed only by exact-four successors (three such prefixes). Also start the unique shortest family and, after each of its first twenty marks, consider every next same-code mark at gap5 (eleven per mark), followed only by exact-four successors. This gives 223 one-excess eventually periodic families. The cyclic modular coefficient update u←u(M⁴)^−1 mod B allows comparing their physical representatives without evaluating M^L for each. K=40 is the first hit in this PARTICULAR family scan, with the gap-five detour after mark12. The lists in §2 and independent literal replay fully specify the counterexample; no assumption about families omitted from the scan is needed.

The key failure is the modular physical coefficient u/B. Even though adding one digit multiplies the modulus by 2187, the new residue coefficient can be more than 2187 times smaller, which is exactly what occurs here. This separates optimal combinatorial mark density from optimal physical height. Compare the [two-sided CRT register](https://github.com/eliottcassidy2000/math/commit/8f51ffdb12ffa0fb3d34d913e1754f72f1e12143), [stopped currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268ee594e1) and [named diagonal classes](https://github.com/eliottcassidy2000/math/commit/9ca37b535e335deca68965cbe6315dccf5f8f483). The actual positive-trajectory Collatz problem remains open.
