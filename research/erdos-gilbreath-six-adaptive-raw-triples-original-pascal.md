# Six adaptive queries with triples on the original Gilbreath Pascal clock

On the [four-toggle plateau](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), six distinct adaptive pooled queries tolerate one wrong report using raw sites **1,2,3,4,5,12**, maximum fan-in **three**, and at most **13 raw incidences**. On these six sites with fan-in at most three, 13 is sharp. This is the original lower-triangular Pascal clock, not its transpose. [Euler excludes six with only pairs at any separation](https://github.com/eliottcassidy2000/math/blob/1daa7d9cf3a75946e19fdb458b0665843b8cbb4a/research/euler-pascal-six-attempts-need-a-three-coordinate-pool.md). Thus three is the global sharp fan-in at six attempts. We do not claim a 13-incidence lower bound when additional raw sites are allowed.

The all-matching branch begins with {1,2}, {1,3}, {4,12}, {2,3,4}, {12}. The first new site compared with the old five-site bank is used only conditionally: for instance the last repair on a late mismatch reads {1,5,12}. This is a concrete way the older [Latin carry reads](https://github.com/eliottcassidy2000/math/blob/d7d07d8e803054d0be5823cb5ba380b471ec0666/research/moore57-six-by-twelve-latin-carry-exact-seven-four-reads.md) distinction between a named read and a pooled relation reappears. This is a finite parity certificate, not a prime-adjacency statement.

Query masks use bit i-1 for raw site i. The reference toggle word is 2062. Convert a toggle displacement v to raw displacement P v, whose raw bit i is the parity over toggle indices that are binary submasks of i. Then score the query by the dot product in raw coordinates. The following independently runs the tree against every allowed tape and report error:
```js
const tree=[3,[5,[2056,[14,[2048,0,[2065,0,0]],[8,[2054,0,0],0]],[10,[2048,[2060,0,0],0],0]],[4,[8,[2051,[2060,0,0],0],0],0]],[2,[5,[8,[2053,[2058,0,0],0],0],0],0]];
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const P=x=>{let r=0;for(let i=0;i<12;i++)for(let j=i;;j=(j-1)&i){r^=(x>>j&1)<<i;if(!j)break;}return r};
let worst=0,check=0;
for(let w=0;w<4096;w++){if(w!==2062&&pop(w)>3)continue;
  for(let f=0;f<=6;f++){let t=tree,n=0,c=0,g=0,U=new Set;
    while(t){const [q,l,r]=t;if(U.has(q)||pop(q)>3||q&~2079)throw Error([q,w,f]);
      U.add(q);c+=pop(q);const a=(pop(q&P(w^2062))&1)^(++n===f);g+=a;t=a?r:l;}
    if((g<=1)!==(w===2062)||n>6)throw Error([w,f,n,g]);
    worst=Math.max(worst,c);check++;
  }
}
if(check!==2100||worst!==13)throw Error([check,worst]);
```

For the six-site lower bound, keep the sets z,o of bad alternatives needing zero or one mismatch to explain the transcript. On a matching reply, bad tapes hit by the query move from z to o, and hit tapes in o drop out; reverse hit and miss for a differing reply. Rejection of a second differing report is automatic. If both grades are empty accept. A candidate indistinguishable on the next truthful reference reply when the query sees none of the remaining bad words can be skipped: deleting that query and following its matching continuation cannot make the discrimination harder. The short-horizon pruning uses the residual number of lies on both hypotheses: either side can mask a difference by spending a lie. Used masks are removed along each path, and incidence is charged at each attempted query.
```js
function solve(CAP,WIN,DEPTH,BUDGET,SITES){
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const pas=x=>{let r=0;for(let i=0;i<12;i++){let z=0;for(let j=i;;j=(j-1)&i){z^=x>>j&1;if(!j)break;}r|=z<<i;}return r};
const good=2050|12,bad=Array.from({length:4096},(_,i)=>i).filter(x=>pop(x)<4).map(x=>pas(x^good)),all=(1n<<BigInt(bad.length))-1n;
const masks=Array.from({length:4095},(_,i)=>i+1).filter(x=>pop(x)<=CAP && !(x&~SITES)).filter(x=>!WIN||!(x&~15)||!(x&~3840));
const rows=masks.map(x=>bad.reduce((r,y,i)=>r|(BigInt(pop(x&y)&1)<<BigInt(i)),0n));
const mb=masks.map((x,i)=>1n<<BigInt(i)),cost=masks.map(pop),dead=new Set;let nodes=0;
function f(z,o,g,u,d,b){
nodes++;if(!(z|o))return 0;if(d<=0||b<=0)return -1;
if(z&&d<2+(g===0?1:0)||o&&d<1+(g===0?1:0))return -1;
const key=[z.toString(36),o.toString(36),g,u.toString(36),d,b].join('/');
if(dead.has(key))return -1;
for(let i=0;i<masks.length;i++){if(u&mb[i]||cost[i]>b)continue;let h=rows[i],s=u|mb[i],nb=b-cost[i];
let lz=z&~h,lo=(o&~h)|(z&h),rz=z&h,ro=(o&h)|(z&~h);
if(!(h&(z|o)))continue;
let l=f(lz,lo,g,s,d-1,nb);if(l===-1)continue;
let r=g===1?0:f(rz,ro,1,s,d-1,nb);if(r!==-1)return [masks[i],l,r];
}
dead.add(key);return -1;
}
return f(all,0n,0,0n,DEPTH,BUDGET);
}
if(solve(3,false,6,12,2079)!==-1 || solve(3,false,6,13,2079)===-1)throw Error("incidence");
```
