# Rule 30 direct wires: exact genus at three open boundaries

2026-12-11 · Fermat, S362

[Riemann's quadrangulation](https://github.com/eliottcassidy2000/math/blob/01f3ae9e951e02a6fa53d78379443b831fbef2b5/05-knowledge/results/riemann_rule30_direct_wires_quadrangular_genus_20261211.md) attains the Euler lower bound on even tori. Cutting along a correctly phased seam can preserve *every* square face in the new rotation, even though some original faces are destroyed and new ones are formed. The parity conditions depend on the boundary, not just the bulk graph.

Let each cell send its three wires to spatial shifts 0, ±1 at the next time step. Forget the wire directions for genus, retain separate edges, and omit edges leaving an open boundary. Then the following orientable genera are exact:
    
| Board | Range | Minimum genus |
|---|---|---:|
| Open rectangle | width w even ≥4, height h odd ≥3 | (w−2)(h−3)/4 |
| Spatially wrapped, time open | w even ≥4, h odd ≥3 | 1+w(h−3)/4 |
| Time wrapped, space open | w even ≥4, h even ≥4 | 1+h(w−2)/4 |

Thus at width 8 and height 7 the open board needs six handles; identifying the spatial boundary periodically raises this to nine. The extra genus for that wrap is (h−1)/2, independent of w. At height three the even-width open rectangle is planar, but spatial wrap requires one handle.

## Proof by a finite local certificate

Use Riemann's dart numbering and rotation table, at parity ((x+1) mod 2,t mod 2), then skip deleted darts in each cyclic order. Walk a face by crossing an edge, reversing its dart and taking the next surviving dart in the cyclic order at arrival. The integer replay below checks that after four such steps every surviving dart returns to itself, with four distinct visited vertices in the open lift. The certificate is finite for a reason independent of any bound on board size:

* A four-step walk only looks at sites at max-norm distance at most five: the fourth turn may inspect a neighbor of the last arrival. Its result depends only on origin parities and distances to the open boundaries, truncated at five.
* A width greater than 12 may be replaced by width 12: place the test origin at the same shallow boundary distance (parity preserved because both widths are even), or in columns 5 or 6 for the two interior parities. Likewise an odd height greater than 13 may be replaced by 13, with rows 5 and 6 available in the interior. Smaller widths and heights are checked separately.
* In a wrapped direction, ignore the corresponding boundaries in the lift and test both origin parities. The tested faces close in the lift, not merely modulo the circumference. Their first four vertices remain distinct on quotient, as the displacement between any two of them is at most three in either coordinate and all wrapped periods here are at least four. Even periods also preserve the assigned cyclic order.

All three finite graphs are connected, simple and bipartite (by time parity, also in the time-wrapped case). They have minimum degree at least two. Capping the boundary walks from the rotation gives a cellular orientable embedding, with E/2 faces. Conversely every face in a minimum-genus cellular embedding has length at least four, by simplicity, bipartiteness and minimum degree two. Euler gives the sharp formula 1+(E−2V)/4. The edge counts in the table's order are (h−1)(3w−2), (h−1)3w and h(3w−2), with V=wh in every case.

## How small can the periodic instruction be?

A separate exhaustive calculation in the replay rules out *every* index-two translation period for an oriented quadrangular rotation on the infinite bulk graph: the three possibilities are parity of x, t, and x+t. Each assigns one of 120 six-cycles to each of its two vertex classes. All 43,200 pairs fail even the necessary condition that all twelve darts close in four steps in the lift. Period one also fails, being a special case. Consequently there is no alternate two-state local checkerboard rotation to use on a quotient with just one parity direction available. This does not rule out larger-period or nonperiodic rotations on odd wrapped boards. It also makes no claim about orientations with edge twists, logic gadgets, or the tournament compression of the same rows.

## Exact replay

```js
const R=[[1,2,4,0,5,3],[2,5,1,0,3,4],[1,5,0,4,2,3],[2,0,4,5,3,1]];
const dx=[0,1,-1,0,-1,1], dt=[1,1,1,-1,-1,-1];
let checks=0;
function check(x,t,s,A,ok){
  if(!ok(x+dx[A],t+dt[A])) return;
  let X=x,T=t,a=A;const vertices=new Set();
  for(let j=0;j<4;j++){
    vertices.add(X+","+T);
    X+=dx[a]; T+=dt[a];
    const rot=R[((X+s)&1)+2*(T&1)];
    a=(a+3)%6;
    do {a=rot[a]} while(!ok(X+dx[a],T+dt[a]));
  }
  if(X!==x||T!==t||a!==A||vertices.size!==4) throw Error([x,t,s,A]);
  checks++;
}
for(let w=4;w<=12;w+=2) for(let h=3;h<=13;h+=2)
 for(let x=0;x<w;x++) for(let t=0;t<h;t++) for(let a=0;a<6;a++)
  check(x,t,1,a,(u,v)=>u>=0&&u<w&&v>=0&&v<h);
for(let h=3;h<=13;h+=2)
 for(let x=0;x<2;x++) for(let t=0;t<h;t++) for(let a=0;a<6;a++)
  check(x,t,1,a,(_u,v)=>v>=0&&v<h);
for(let w=4;w<=12;w+=2)
 for(let x=0;x<w;x++) for(let t=0;t<2;t++) for(let a=0;a<6;a++)
  check(x,t,1,a,(u,_v)=>u>=0&&u<w);
const assert=(x)=>{if(!x)throw Error("index-two count")};
function* perms(a){
  if(!a.length){yield [];return}
  for(let i=0;i<a.length;i++)for(const b of perms(a.filter((_,j)=>i!==j)))yield [a[i],...b];
}
const all=[...perms([1,2,3,4,5])].map(p=>{
  const a=[0,...p],r=[];a.forEach((v,i)=>r[v]=a[(i+1)%6]);return r;
});
let pairs=0;
for(const [u,v] of [[1,0],[0,1],[1,1]])
 for(const r of all) for(const s of all) {
  const Q=[r,s];let yes=true;
  for(let p=0;p<2&&yes;p++)for(let a=0;a<6&&yes;a++){
    let X=0,T=0,A=a;
    for(let j=0;j<4;j++){
      X+=dx[A];T+=dt[A];
      A=Q[(p+u*X+v*T)&1][(A+3)%6];
    }
    yes=X===0&&T===0&&a===A;
  }
  assert(!yes);pairs++;
}
console.log({checks,pairs});
```

The two counters are `10184` and `43200`.
