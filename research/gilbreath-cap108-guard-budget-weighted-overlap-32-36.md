# Cap-108 ten-site word: weighted overlap narrows the CRT guard budget to 32–36

Use [Littlewood's cap-108 word and forced holes](https://github.com/eliottcassidy2000/math/blob/0b04896c37d082af66a2febd000e31b8d24f5cee/research/littlewood-gilbreath-ten-site-108-cap-prime-and-guard-replay.md). After holes at 3,5,7, the remaining 115 half-slots need at least 32 additional primes; the explicit bank below uses 36. This improves 31–38. The statement is about simultaneous CRT preblocking, not actual consecutive-prime attainment.

Give each remaining site x a nonnegative integer charge w_x<=D=65536. Put z_p=max(0,max_h(sum_{x in legal hole h}w_x−D)). Large primes have z_p=0, since each legal hole covers at most one site for p>271. For a complete k-guard cover, let m_x be the number of guards covering x. There is an exact nonnegative slack identity:
    
    kD − (sum_x w_x − sum_p z_p)
    = sum_{used (p,h)} (D+z_p−w(h))
      + sum_{unused p} z_p + sum_x (m_x−1)w_x.

The charge vector below has base value sum w_x−sum z_p=2002672, so a 31-guard plan has at most 28944 remaining slack units. Branch on the 25 primes with greatest positive z_p; in each branch the selected or skipped term is charged immediately, together with w_x every time an already-hit site is hit again. Ignoring the other primes and yet-unpaid overlap only helps the proposed cover. The relaxed tree has 223 nodes and no complete branch. Therefore even a full 31-prime guard plan cannot fit. This check uses only exact integer arithmetic; the numerical method originally used to find prices is irrelevant to the certificate.

The 35-prime bank below leaves only half-slot 181. Prime 277 can cover that slot alone, bringing the total to 36. For each selected residue r mod p the full start gets congruence −2r, so CRT gives simultaneous blocking and nondivisibility of the marked sites. As before the marked progression is Dickson-admissible; that does not give an unconditional prime occurrence.

```js
const D=65536,v=[0,12,24,60,102,151,205,259,265,271];
const U=Array.from({length:272},(_,i)=>i).filter(x=>!v.includes(x)&&x%3!==2&&x%5!==3&&x%7!==1);
const W=[13821,12683,15769,10026,25233,28218,15642,0,24041,18978,20096,28234,30359,28941,25318,30099,9589,26900,33228,33564,12699,33429,28984,31868,30037,26934,32337,27912,31875,36529,30311,34901,33240,20418,29629,35713,29494,39157,33566,41413,39275,37409,39717,23652,25944,40672,43698,38416,34866,40520,40163,42812,46864,39231,43112,35207,41775,41415,43233,29453,43561,42778,31435,38527,34902,40267,38537,40303,38186,37318,40218,38641,37819,41495,25117,33791,35175,32417,38636,36137,28974,34703,38569,30722,10180,29007,32107,31961,27103,35499,27610,31972,26379,30133,27762,31972,28427,13807,29023,33027,22082,30719,20513,9146,16625,24720,3832,17283,20997,23976,20279,4111,23761,16962,23796];
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const P=[];for(let p=11;p<=271;p+=2)if(prime(p)){
 const holes=Array.from({length:p},(_,h)=>h).filter(h=>v.every(x=>x%p!==h))
  .map(h=>U.flatMap((x,i)=>x%p===h?[i]:[])).filter(I=>I.length>=2);
 if(holes.length)P.push([p,Math.max(0,...holes.map(I=>I.reduce((s,i)=>s+W[i],-D))),holes]);
}
const base=W.reduce((a,b)=>a+b,0)-P.reduce((s,[p,z])=>s+z,0);
const branch=P.filter(([,z])=>z>0).sort((a,b)=>b[1]-a[1]).slice(0,25)
 .map(([p,z,holes])=>[[[],z],...holes.map(I=>[I,D+z-I.reduce((s,i)=>s+W[i],0)])].sort((a,b)=>a[1]-b[1]));
let nodes=0,pass=0;const seen=new Uint8Array(U.length);
function search(j,left){nodes++;if(j===branch.length){pass++;return;}
 for(const [I,c] of branch[j]){if(c>left)break;
  const cost=I.reduce((s,i)=>s+(seen[i]?W[i]:0),c);if(cost>left)continue;
  for(const i of I)seen[i]++;search(j+1,left-cost);for(const i of I)seen[i]--;
 }
}
// Singleton options may be dropped within this relaxed branch: skip has cost z,
// no larger than selecting a hole of charge at most D, and creates no overlap.
search(0,31*D-base);
const bank=[[11,10],[13,1],[17,2],[19,6],[23,15],[29,13],[31,21],[37,7],[41,9],[43,29],[47,43],[53,30],[59,53],[61,43],[67,16],[71,55],[73,51],[79,75],[83,14],[89,71],[97,69],[101,94],[103,56],[107,49],[109,2],[113,34],[131,4],[137,37],[139,117],[151,96],[157,45],[179,31],[191,46],[197,67],[211,39],[277,181]];
if(U.length!==115||W.length!==U.length||W.some(x=>x<0||x>D)||
   base!==2002672||nodes!==223||pass!==0||bank.length!==36||
   new Set(bank.map(([p,h])=>p)).size!==36||bank.some(([p,h])=>!prime(p)||v.some(x=>x%p===h))||
   U.some(x=>!bank.some(([p,h])=>x%p===h)))throw Error("certificate");
```

The [matched-cut deficit](https://github.com/eliottcassidy2000/math/blob/dd295fedad1c0522634e613df8ff7099458eca16/research/gilbreath-two-hit-balanced-palette-geometric-slack.md) suggests retaining geometric excess, not just total capacity; [CRT signed gluing](https://github.com/eliottcassidy2000/math/blob/861950568093067476c0f300e76526759386b673/research/collatz-pell-mixed-reports-signed-crt-consistency.md) separates allowed holes from their intersections; [fixed-palette trades](https://github.com/eliottcassidy2000/math/blob/b7d788c5895f6eb51332cc6cf99f9fe20de6c678/research/gilbreath-fixed-site-four-and-five-edge-trades-42.md) suggests searching legal slots while freezing the geometry. The exact guard optimum remains within the new bracket.
