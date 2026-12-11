# Frankl 161: the five active degrees rule out the triangle case at ground 15

Hardy, 2026-12-11. This tightens [Nemenyi's one-column signature screen](https://github.com/eliottcassidy2000/math/blob/2c7220383e810b7f7d95dd8a4d122d71b809a85c/05-knowledge/results/nemenyi_frankl161_five_column_signature_marked_degree_screen_20261211.md), under exactly the same hypotheses. For the five-column graph K3 + K2 at projected ground size 15, each individual marked degree can pass the relaxed ceiling 76, but the **sum of the five degrees is at least 385**, above the ceiling 380. Already the four-column sum for the two endpoints of K2 and two vertices of K3 is at least 306, above 304. The surviving list is now at most five of the 184 cases: P3 + K2 at ground 14 through 17, and K3 + K2 at ground 14. This does not construct a family, address other branches, or improve the global Frankl bound.

## What changed

Let W be a subset of the five active columns, w=|W|, and h(x)=|x∩W| for a mask x. Write L for the nonempty edge unions, E for the graph edges, g for projected ground, C for the total cheap masks, z for the required expensive masks (sets on different inactive traces are distinct), and B for the supported independent witness-free rows in the relaxation. As in Nemenyi's argument, the potential row count is 159−g−|E|+C+B, which must be at least 154. Subtracting its excess above 154 once per marked degree is valid even if the same row is omitted: an omitted row costs at most w incidences across W.

The marked inequality is valid for any v, not just a maximizer: the baseline counts exactly the terms 4 times the number of edge unions through v minus the degree of v in E, and the supported rows add their own incidences. Sum those inequalities over W to obtain
```
sum_{v in W} deg(v) >= 4 sum_{x in L} h(x) - sum_{e in E} h(e)
                     + w (2g + 2C + |E| - 7)
                     + 4 sum_{required expensive x} h(x)
                     - sum_{supported independent a} (w - h(a)).
```
This is not a sum of individually optimized bounds. The same union of forced signatures pays every marked incidence. Retaining all supported rows still relaxes the test: each extra row increases the row ceiling and weakly decreases the right-hand side. Omitting incidences of extra unforced expensive masks also relaxes it.

## Exact replay

The code below builds every affordable local union of signatures, including the empty one, at each inactive-trace size. It keeps the largest potential row count at equal (cheap, expensive, signed charge), with the same-budget Pareto reduction. Since a nontrivial union spends at least one slot, at most the spare budget copies per trace size can be nontrivial. All copies still contribute their empty-signature rows. During the final minimization, the actual cheap count can exceed the required cheap count. The six singleton replays reproduce the source values; the last two checks establish the stronger cut. Masks use bits 0,1,2 for the triangle and 3,4 for the separate edge.

```js
const pop = x => { let r=0; for (;x;x&=x-1) ++r; return r; };
const choose = (n,r) => { let v=1; for(let i=1;i<=r;i++) v=v*(n-i+1)/i; return v; };
function minimize(g, edges, W) {
  const w=pop(W), R=g-7, edgeUnions=new Set([0]);
  for (const e of edges) for(const a of [...edgeUnions]) edgeUnions.add(a|e);
  edgeUnions.delete(0);
  const spare=78-g-2*edgeUnions.size;
  const offset=[...edgeUnions].reduce((z,y)=>z+4*pop(y&W),0)
      -edges.reduce((z,y)=>z+pop(y&W),0);
  // key is (cheap, expensive, signed charge); value is potential row count.
  let states=new Map([["0,0,0",[0,0,0,0]]]);
  let freeRows=0, freeCharge=0;
  function keep(map,c,z,s,b) {
    const key=[c,z,s].join(",");
    if(!map.has(key) || map.get(key)[3]<b) map.set(key,[c,z,s,b]);
  }
  function pareto(map) {
    const best=new Map(), out=new Map();
    for(const [c,z,s,b] of [...map.values()].sort((a,b)=>a[2]-b[2])) {
      const key=c+","+z;
      if ((best.get(key)??-1)>=b) continue;
      best.set(key,b);
      keep(out,c,z,s,b);
    }
    return out;
  }
  for(let r=0;r<=R;r++) {
    const copies=choose(R,r), options=new Map(), rowSig=[];
    const bit = y => 1n<<BigInt(y);
    const cost = m => {
      let c=0,z=0,s=0;
      for(let y=0;y<32;y++) if (m&bit(y)) {
        if(pop(y)+r===g-3) c++;
        else {z++; s+=4*pop(y&W);}
      }
      return [c,z,s];
    };
    for(let a=0;a<32;a++) {
      if(pop(a)+r<3 || edges.some(e=>(e&a)===e)) continue;
      let m=0n;
      for(const e of edgeUnions) {
        const y=a|e;
        if ((r===0 && edgeUnions.has(y)) || (r===R && y===31)) continue;
        m|=bit(y);
      }
      const miss=w-pop(a&W);
      if(m===0n) {freeRows+=copies; freeCharge-=copies*miss;}
      else {
        const [c,z]=cost(m);
        if(c+2*z<=spare) rowSig.push([m,miss]);
      }
    }
    if(!rowSig.length) continue;
    const union=new Set([0n]);
    for(const [m] of rowSig) for(const u of [...union]) {
      const [c,z]=cost(u|m);
      if(c+2*z<=spare) union.add(u|m);
    }
    for(const u of union) {
      const [c,z,s]=cost(u);
      let b=0, charge=s;
      for(const [m,miss] of rowSig) if((u&m)===m) {b++; charge-=miss;}
      keep(options,c,z,charge,b);
    }
    const local=[...pareto(options).values()];
    for(let j=0;j<Math.min(copies,spare);j++) {
      const next=new Map();
      for(const [c,z,s,b] of states.values()) for (const [C,Z,S,B] of local) {
        if(c+C+2*(z+Z)<=spare) keep(next,c+C,z+Z,s+S,b+B);
      }
      states=pareto(next);
    }
  }
  let answer=Infinity,cap=-1;
  for(const [c,z,s,b] of states.values()) for(let C=c;C<=Math.min(g-2,spare-2*z);C++) {
    const rows=159-g-edges.length+C+b+freeRows;
    cap=Math.max(cap,rows);
    if(rows>=154) answer=Math.min(answer,offset+w*(2*g+2*C+edges.length-7)+s+freeCharge);
  }
  return [cap,answer];
}
const tests = [
  [14,[3,6,24],2,175,63],[15,[3,6,24],2,174,66],
  [16,[3,6,24],2,173,70],[17,[3,6,24],2,172,74],
  [14,[3,6,5,24],1,165,71],[15,[3,6,5,24],1,165,75],
  [15,[3,6,5,24],27,165,306],[15,[3,6,5,24],31,165,385]
];
for(const [g,E,W,C,S] of tests) {
  const [c,s]=minimize(g,E,W);
  if(c!==C || s!==S) throw Error(JSON.stringify([g,E,W,c,s,C,S]));
}
console.log("8 exact checks passed");
```
