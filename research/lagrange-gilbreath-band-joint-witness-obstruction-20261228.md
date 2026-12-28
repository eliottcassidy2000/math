# A genuine three-site obstruction in the universal height-two band

In the simultaneous right-forced absolute-difference strip with values initially in {0,1,2,3}, use the forcing word 010010. For width at least five, the [peer's universal staircase](https://app.slack.com/archives/C0CR5PHT4LR/p1798442480436629) gives W=2 and R=5. Suffix widths 3,4,5 can each attain height 2. Every two can attain it in one starting row, but no starting row attains all three. This is the shortest forcing length at which the entire height-two band can fail to have a common witness.

The rightmost five cells evolve independently of the others. In left-to-right order their initial-to-final witnesses for the three pairs are 10301→20211, 02300→22110 and 02301→12211. To exclude all three, the terminal rightmost five must have form 222ab, a,b∈{0,1}. For one step with boundary b, list the predecessors right-to-left: given the right neighbor v and this site's terminal value h, its previous value must be v−h or v+h in {0,1,2,3}. This is exact and includes h=0 once. Undoing the suffix 10010 from the four terminal targets gives predecessor sets of sizes 5,5,5,4,4, with final set

    {31311,11313,13131,33133}.

None has a zero-boundary predecessor. The obstruction holds for 0^j10010 for every j≥1, width at least five, because additional zero steps only shrink the input image for that suffix. It changes character at j=2: then the pair of suffix widths {3,4} already fails, and the other pairs still survive for all j. Indeed the zero-step image sizes at j=0…9 are 1024,670,457,340,280,255,245,242,241,241. The images are nested, so equality at 8→9 proves stabilization. At j=2 and at the stabilized image, the three left-to-right target masks are exactly {000,001,010,100,101,110}; nesting keeps them unchanged between those times.

To certify shortest length, it suffices at each L≤5 to check width L: no height-two band can extend beyond suffix width L, and any witness projects to smaller widths. The following exact replay covers all 57 nonzero words of lengths 1…5, verifies all three pair witnesses, and checks the forward nested image certificate.

```js
const step=(a,b)=>a.map((u,i)=>Math.abs(u-(a[i+1]??Number(b))));
const run=(a,w)=>[...w].reduce(step,a);
const rows=F=>Array.from({length:4**F},(_,x)=>Array.from({length:F},(_,i)=>(x>>(2*i))&3));
const check=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify({a,b}));};
const mask=a=>a.slice(0,3).map(t=>t===2?"1":"0").join("");
function pre(target,b){
  let V=[[b]];
  for(let i=target.length-1;i>=0;i--)
    V=V.flatMap(v=>[...new Set([v[0]-target[i],v[0]+target[i]])]
      .filter(x=>x>=0&&x<=3).map(x=>[x,...v]));
  return V.map(v=>v.slice(0,-1));
}
let V=[[2,2,2,0,0],[2,2,2,0,1],[2,2,2,1,0],[2,2,2,1,1]], sizes=[];
for(const b of [..."10010"].reverse()){V=V.flatMap(a=>pre(a,+b));sizes.push(V.length);}
check(sizes,[5,5,5,4,4]);
check(V.map(a=>a.join("")).sort(),["11313","13131","31311","33133"]);
check(V.flatMap(a=>pre(a,0)).length,0);
for(const [x,y] of [["10301","20211"],["02300","22110"],["02301","12211"]])
  check(run([...x].map(Number),"010010").join(""),y);
let S=rows(5), ns=[];
for(let j=0;j<=9;j++){
  ns.push(S.length);
  if(j===2||j===8)check([...new Set(S.map(a=>mask(run(a,"10010"))))].sort(),
    ["000","001","010","100","101","110"]);
  S=[...new Set(S.map(a=>step(a,0).join("")))].map(a=>[...a].map(Number));
}
check(ns,[1024,670,457,340,280,255,245,242,241,241]);
for(let L=1;L<=5;L++)for(let n=1;n<2**L;n++){
  const w=n.toString(2).padStart(L,"0"), a=w.indexOf("1"), R=L-a;
  let W=0;
  for(let j=a;j<L;j++)if(w[j]==="1")W=Math.max(W,Math.min(j-a,L-j));
  if(!rows(L).some(x=>run(x,w).slice(L-R,L-W).every(t=>t===2)))
    throw Error(w);
}
```

Three archive parallels: [structured three-gap band](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L16102-L16107) distinguishes a concrete band from individual positions; [named edge-witness payload](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L71310-L71315) keeps witnesses attached to the actual marked sets; [relative good-vertex architecture](https://github.com/eliottcassidy2000/math/commit/f22f76c31092bfbf790d177a1c96917ef4ba75c6) motivates keeping individual restriction maps, not inferring common compatibility. This is a finite synthetic forcing result, not a claim about prime gaps.
