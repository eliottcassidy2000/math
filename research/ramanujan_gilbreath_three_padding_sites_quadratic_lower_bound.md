# Three sparse even pads cannot buy a linear Gilbreath flag lift

The [four-site construction](https://github.com/eliottcassidy2000/math/blob/5ac584aee67eb06465df8570529ef59403e0e58f/research/gilbreath-four-even-padding-sites-linear-growth.md) gives linear growth behind the right-hand isolated 00100 flag, and a finite triangular optimum for three pads through depth 20. The [unrestricted lift](https://github.com/eliottcassidy2000/abstract-structures/blob/81288f85a5641c53e0756b60e6f680297bd3cfe0/abstract-concepts/gilbreath-even-padding-exact-right-lineage-cap.md) has exact cap d or d+1. **Four is the least number of positive even padding sites per row that permits O(d) height:** with at most three sites the height through depth d is Ω(d²), uniformly over finite lifts. We do not assert that the precise triangular coefficient remains optimal at every depth.

## A small exact entrance classification, no height cutoff

Start from exact terminal row (0,0,1,0,0). The first nonzero pad, if any, must be at depth 1: otherwise the previous pad is all zero and its positive predecessor would be constant on at least four sites. At depth 1 the pad is (a,a,a) for some positive even a, and the suffix is (a+1,a+1,a+1). From then on every pad has a zero anchor (its width is at least four and its support at most three), so all its entries are multiples of a. We may enumerate **normalized** pad rows independently of a.

At depth 7 there are exactly 72 normalized pad rows. All have three central zeros between their first and last three cells. In the rightmost triple (b,q,p) measured now in integer height units, b∈{0,a}; if b=0 then q∈{0,a}; if b=q=0 then p∈{0,a}. One more entrance check on the first two suffix values c,y: if b=0, p+q>0 and p≤a, then y>c+a at depth 7. The enumeration below is independent of a and verifies these finite statements. The central three zeros always extend by one in reverse (four equal positive precursors would violate support three), so both outer widths are fixed. In the right pad, b is constant, |q_t−b|=q_(t−1) and |p_t−q_t|=p_(t−1).

## The quadratic estimate

The first and second suffix registers obey
```
c_t=c_(t−1)+p_t;
y_t=c_t+y_(t−1), or c_t−y_(t−1), with minus allowed only for even y_(t−1).
```
In particular y_t has parity t mod 2 (the right suffix lineage), so every even step is plus. The third register z_t=x±z_(t−1) with x=y_t, and its minus is allowed only for even z_(t−1) not exceeding y_t.

* If b=a and q crosses above a, it thereafter increases by a each step. On that final phase p_t+p_(t−1)≥q_t, so c, which sums p, grows quadratically in the phase length.
* Before such a crossing q alternates between 0 and a. If p crosses above a in this phase it then increases by q_t each step, giving quadratic c on that phase as well. While p≤a, its pattern has two zero steps and two positive steps per four (up to a shift), since q=0 keeps p unchanged and q=a complements it. Hence there is an odd step t with p_t=0 within four steps. On it y must add: the preceding even step gave y_(t−1)=c_(t−1)+y_(t−2)>c_t. After that addition y exceeds the next c (note c>a and every increment of c here is ≤a), and all later y-steps add while this phase lasts. Since c increases by 2a every four steps, y grows at least quadratically in the length of that bounded phase.
* If b=0 and q=a, p either exceeds a and grows by a each step, or it alternates between 0 and a until it exceeds a. In the bounded phase the entrance condition y>c+a ensures every step adds, and c grows by a every two steps. If b=q=0 and p=a, the same entrance condition applies and c rises by a every step.
* If the right pad is zero at depth 7, it stays zero forever: its triangular inverse is unique from the fixed zero to its left. Then c is an odd positive constant. After an even y-step has added the preceding positive odd y, y>c forever and grows linearly. At t≡2,3 mod 4, z must add twice successively (the two preceding z parities are odd). Once y_(t−1)>c, the resulting z_t exceeds y_(t+1), so no later subtraction fits and z grows quadratically. The initial bounded waiting time is uniform, since y increases by c.

There are at most three consecutive phases in the b=a case: both bounded, p above a with q bounded, then q above a. One has length at least a third of the available depth after the entrance. The estimates above give Ω(d²) with absolute constants (a≥2), even if a transition occurs very late. Zero pad for the whole history already gives exact triangular growth. Together with the explicit four-site construction this proves the support threshold, not a prime-wall result.

## Exact entrance replay

The code anchors the first zero in every candidate padding row, then extends left and right using the two integer choices. Because any allowable row has a zero, this is exhaustive without a cutoff. For the suffix inequalities, check a=2,4,6,8,10,12. Beyond a=10 every sign and target inequality is decided by the slope of an affine function of a whenever that slope is nonzero: constants in c are 1, those in y have magnitude at most 7, and those in y−c−a at most 8. Parities are independent of a even. Thus the branch structure and the inequalities are constant beyond that bound. The finite assertion tested 30 qualifying suffix states across the six values.

```js
const next=(y,K)=>{
 const out=new Map,n=y.length+1;
 for(let anchor=0;anchor<n;anchor++){
  const X=Array(n).fill(0);const f=(i,k)=>{
    if(i===n){out.set(X.join(),X.slice());return;}
    if(i===anchor){if(i&&Math.abs(X[i-1])!==y[i-1])return;X[i]=0;f(i+1,k);return;}
    if(i===0){let initmax=y.slice(0,anchor).reduce((a,b)=>a+b,0);for(let c=0;c<=initmax;c++){X[i]=c;f(i+1,+(c>0));}return;}
    const v=y[i-1],z=X[i-1];
    for(const u of (v?[z+v,z-v]:[z]))if(u>=0&&k+(u>0)<=K){X[i]=u;f(i+1,k+(u>0));}
  };f(0,0);
 }
 return [...out.values()];
};
let P=[[1,1,1]];
for(let t=2;t<=7;t++){const U=new Map;for(const o of P)for(const p of next(o,3))U.set(p.join(),p);P=[...U.values()];}
if(P.length!==72)throw Error("bank");
for(const p of P){const [b,q,v]=p.slice(-3);if(p.slice(3,-3).some(Boolean)||b>1||(!b&&q>1)||(!b&&!q&&v>1))throw Error(p);}
for(const a of [2,4,6,8,10,12]){let B=[{p:[1,1,1],c:a+1,y:a+1}];for(let t=2;t<=7;t++){const U=new Map;for(const o of B)for(const p of next(o.p,3)){const c=o.c+a*p.at(-1);for(const y of [c+o.y,...(o.y%2===0&&o.y>0?[c-o.y]:[])])if(y>=0)U.set([p,c,y].join(),{p,c,y});}B=[...U.values()];}
for(const o of B){const [b,q,v]=o.p.slice(-3);if(!b&&q+v>0&&v<=1&&o.y<=o.c+a)throw Error([a,o]);}}
```
