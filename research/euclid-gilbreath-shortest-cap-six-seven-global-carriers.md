# Sharp site minima at cap six and cap seven

The [sharp cap-five results](https://github.com/eliottcassidy2000/math/blob/16d7bef11653a9069f92ee320309cf740a09d7c4/research/weil-gilbreath-shortest-cap-five-global-menu-carriers.md) extend to the [next two alphabet rungs](https://github.com/eliottcassidy2000/math/blob/c86f08990e814108b22eef7d534438d5d318379c/research/shannon-gilbreath-cap-six-seven-global-prime-menu-hypergraph.md). In the root-527 mod 1155, half-span 625 frame, count both endpoints. The three maximal cap-six menus each require **127 sites**. The unique maximal cap-seven menu (all primes) requires **111 sites**. These minima hold already on their named small cores; adding every allowed larger prime costs no extra site.

| Gap cap | Small core | Feasible root-phase tuples | Tuples attaining minimum for small core | Global minimum sites |
|---:|---|---:|---:|---:|
| 6 | 19,23 | 10 | 8 | 127 |
| 6 | 17,23 | 12 | 6 | 127 |
| 6 | 17,19 | 2 | 2 | 127 |
| 7 | 13,17,19,23 | 164 | 2 | 111 |

For cap six the matching upper certificate omits precisely 13 and the absent member of {17,19,23} from the allowed added-prime menu. For cap seven the certificate is admissible at every prime. This improves the previous all-tail upper certificates (128–130 and 119 sites respectively).

### Why the lower bound checks only the small core

With phases chosen, admissible offset sites are linearly ordered. Greedily select the farthest site within the gap cap. After k moves it is at least as far right as any other feasible path with k moves: if another path has not passed the greedy site, its next site is either no farther than that site already, or lies among the feasible greedy choices. If the greedy path stops at a hole, no other path can cross it. Thus exhaustive enumeration of the small-core phases and greedy path lengths gives a lower bound for every extended menu.

The four matching upper words below are checked directly. If the chosen word has n sites, any prime larger than n has a missing class automatically. Small prime phases may be joined by CRT. No primality assumptions enter the minimum or the certificates.

```js
const V=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
const P=[];for(let i=2;i<=170;i++)if(!P.some(p=>p*p<=i&&i%p===0))P.push(i);
function legal(G){return V.filter(s=>G.every(([p,r])=>(r+2*s)%p));}
function path(S,B){let j=0,x=[0];if(S[j]!==0||S.at(-1)!==625)return null;
 while(j+1<S.length){let k=j;while(k+1<S.length&&S[k+1]-S[j]<=B)k++;if(k===j)return null;x.push(S[k]);j=k;}return x;}
function bestFor(ps,B){let all=[],min=1e9,visits=[],temp=[];function rec(i,S){if(i===ps.length){let x=path(S,B);if(!x)return;visits.push([temp.slice(),x.length]);if(x.length<min){all=[];min=x.length;}if(x.length===min)all.push([temp.slice(),x]);return;}let p=ps[i];for(let r=1;r<p;r++)if((r+1250)%p){let Z=S.filter(s=>(r+2*s)%p);if(!path(Z,B))continue;temp.push([p,r]);rec(i+1,Z);temp.pop();}}
 rec(0,V);return [min,all,visits.length];}

const rows=[
  {
    "missing": 17,
    "g": 6,
    "base": [
      19,
      23
    ],
    "phase": [
      [
        19,
        8
      ],
      [
        23,
        10
      ],
      [
        29,
        6
      ],
      [
        31,
        11
      ],
      [
        37,
        1
      ],
      [
        41,
        4
      ]
    ],
    "w": "165454656466546546534665364656466546545636465643654566636634656645466363566366643656463654654665366646356463564564656636645634",
    "sites": 127,
    "num": 10,
    "opt": 8
  },
  {
    "missing": 19,
    "g": 6,
    "base": [
      17,
      23
    ],
    "phase": [
      [
        17,
        4
      ],
      [
        23,
        5
      ],
      [
        29,
        14
      ],
      [
        31,
        2
      ],
      [
        37,
        2
      ]
    ],
    "w": "165634665466543564656643564564566466266634665634654656456636454665646266466356646536463654654566466545456643666546365465636634",
    "sites": 127,
    "num": 12,
    "opt": 6
  },
  {
    "missing": 23,
    "g": 6,
    "base": [
      17,
      19
    ],
    "phase": [
      [
        17,
        4
      ],
      [
        19,
        9
      ],
      [
        29,
        21
      ],
      [
        31,
        2
      ],
      [
        37,
        11
      ],
      [
        41,
        5
      ]
    ],
    "w": "165463656466546546536463654666266463566454665646354666536364654665466266466366546536465454566366646545456643666534666356636634",
    "sites": 127,
    "num": 2,
    "opt": 2
  },
  {
    "missing": null,
    "g": 7,
    "base": [
      13,
      17,
      19,
      23
    ],
    "phase": [
      [
        13,
        7
      ],
      [
        17,
        11
      ],
      [
        19,
        17
      ],
      [
        23,
        5
      ],
      [
        29,
        18
      ],
      [
        31,
        4
      ],
      [
        37,
        6
      ],
      [
        41,
        20
      ]
    ],
    "w": "75675645756757567665675672765756645754567576267572676573656765645667567576636665757537657656675675756735667654",
    "sites": 111,
    "num": 164,
    "opt": 2
  }
];
for(const {missing,g,base,phase,w,sites,num,opt} of rows){
 const a=bestFor(base,g);
 if(a[0]!==sites||a[1].length!==opt||a[2]!==num)throw Error("minimum "+base);
 let s=0,X=[0,...Array.from(w,x=>s+=+x)];
 if(X.length!==sites||s!==625||Math.max(...Array.from(w,Number))!==g||X.some(x=>!V.includes(x)))throw Error("carrier");
 for(let [p,r] of phase)if(X.some(x=>(r+2*x)%p===0))throw Error("phase");
 for(let p of P)if(p>=13&&p<=sites&&!(missing&&(p===13||p===missing))&&new Set(X.map(x=>2*x%p)).size===p)throw Error("tail "+p);
}
```

## Exact size on every compatible menu

The lower bound 127 for cap six needs **no extra prime** at all: the original wheel's greedy path already has 127 sites. Every compatible cap-six menu is contained in a maximal one, so the certificates above give 127 for every compatible menu.

For cap seven the exact minimum on **any finite added-prime menu** is **110 + [13 is included]**. The original wheel gives the lower bound of 110, and adding 13 alone raises it to 111. The all-prime 111-site witness above gives the upper bound whenever 13 is present. With 13 absent, the following shortest word avoids a phase at every other prime:
```
7567627575675666766567567276575666375756757567575673566456766546567567572676665756753757656676575756667267654
```
In the main replay, the simple additional checks are:
```js
if(bestFor([],6)[0]!==127||bestFor([],7)[0]!==110||bestFor([13],7)[0]!==111)throw Error("small core");
let s=0,X=[0,...Array.from("7567627575675666766567567276575666375756757567575673566456766546567567572676665756753757656676575756667267654",v=>s+=+v)];
if(s!==625||X.length!==110||X.some(v=>!V.includes(v))||Math.max(...X.slice(1).map((v,i)=>v-X[i]))!==7||
  P.some(p=>p>=17&&p<=110&&new Set(X.map(v=>2*v%p)).size===p))throw Error("full menu without 13");
```
Thus large primes neither change a feasible cap-six length nor affect the cap-seven cost except through the single named prime 13. This remains a carrier statement.
