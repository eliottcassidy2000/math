# All square-maximizers under one-step Rule 30 time symmetry

Use the [sharp square-face ceilings](https://github.com/eliottcassidy2000/math/commit/7fb0b7a4ceb109bb1d203df433e5f97affdb3694). For width m>=6 and time period n>=6, write N=mn. Classify column arrays with marked spatial origin and chosen surface orientation.

* **Preserving:** attaining exactly 4N/3 squares forces the period-three array `123450 / 203514 / 241530`, up to a cyclic shift or horizontal reflection. There are six arrays if 3 divides m, none otherwise. All have genus 1+N/3-m/3, as in Euler's voltage count.
* **Reversing:** n must be even. Attaining exactly N squares allows two mirrored, full binary overlap families and two exceptional alternating arrays (the latter only when m is even). Hence exactly 2^(m+1)+2[2 divides m] marked arrays. All square-maximizers at odd width have genus 1+N/2-n/2. At even width their genus ranges from 1+N/2-n to 1+N/2-2; the possible intermediate values follow from the gcd below. This classifies square-maximizers, not minimum-genus rotations that may use fewer squares.

## Tight pair states

Keep the notation A,B,r and the preserving potential V from the linked certificate. In the preserving graph retain only pair transitions (i,j)->(j,k) with 3r-8+V(i,j)-V(j,k)=0. In the reversing graph retain only r=4. A periodic array attains equality iff its whole state cycle uses retained edges. Thus only edges internal to cyclic strongly connected components matter.

The preserving tight graph has two cyclic components; each is a directed triangle. Horizontal reflection x->-x interchanges them. In the reversing case one component is a directed 2-cycle with words `301452 / 125034`. The other components are three-bit overlap graphs: for one, label a consecutive pair (b_x,b_(x+1)) by the following even-time rotation:

    00 : 203514    01 : 305214    10 : 143052    11 : 140253.

Its pair states are exactly the 8 overlapping triples of bits. The allowed transitions are precisely shifting by one and appending a free bit, with 16 edges. The other eight-state component is its horizontal mirror with spacetime dart labels reflected. This proves the marked count. A replay of the finite graph is below.

## Voltage from one alternating sum

In the displayed binary family, the only four nonsquare darts at each column across its two time parities are the two directions delta=+1,-1 for each t mod 2. They advance x by delta and t by delta*(-1)^(t+b_x). They follow each other monotonically in x. This is a local check: after deleting the four-face darts one can verify the stated four survivors and their successors on the two time parities and all assignments in a six-bit neighborhood of x. A closed four-step path cannot go beyond x±2; discard any step from which closure within the remaining time is impossible. The rotation at a visited column uses that column and the following bit, explaining the six-bit window.

For even m, let S=sum_x (-1)^(x+b_x). There are four residual cycles in the m-by-2 quotient, each with time voltage of magnitude |S|/2 in two-row units. Each splits into gcd(n/2,|S|/2) cycles on the m-by-n graph. Euler gives

    g = 1+N/2 - 2 gcd(n/2, |S|/2).

All |S|/2 in {0,...,m/2} are possible, and gcd(n/2,0)=n/2. For odd m the return after one spatial lap flips the time parity; after two laps the time displacement cancels. So the two residual cycles split into n/2 copies each, yielding the stated genus. The mirrored family has the same formulas. In the exceptional alternating family the residual two-dart faces in the 2x2 quotient have voltage (±1,±1); each lifts to gcd(m/2,n/2) faces. Thus it has the even formula with |S|=m.

In the preserving triangle, its 18 darts give four ordinary squares and the two one-dart quotient faces 1 and 4 with voltages (0,±1). Their lifts account for 2m/3 faces, proving the genus formula for the entire equality class.

## Exact component replay

Run this inside the sign loop of the [prior certificate](https://github.com/eliottcassidy2000/math/commit/7fb0b7a4ceb109bb1d203df433e5f97affdb3694), after computing V. It compares every internal edge of every cyclic component with the explicit languages above.

~~~js
const G=Array.from({length:14400},()=>[]), H=G.map(()=>[]);
for(let ij=0;ij<14400;ij++)for(let k=0;k<120;k++){
  const jk=120*(ij%120)+k, r=A[ij]+A[jk]+2*B[120*ij+k];
  if(s?r===4:3*r-8+V[ij]-V[jk]===0){G[ij].push(jk);H[jk].push(ij);}
}
const visited=new Uint8Array(14400), order=[];
function walk(i,J,O){if(visited[i])return;visited[i]=1;for(const j of J[i])walk(j,J,O);O.push(i);}
for(let i=0;i<14400;i++)walk(i,G,order);
visited.fill(0);
const actual=[];
for(const i of order.reverse()){
  if(visited[i])continue;
  const C=[];walk(i,H,C);
  if(C.length===1&&!G[i].includes(i))continue;
  const set=new Set(C);
  for(const u of C)for(const v of G[u])if(set.has(v))actual.push(u+":"+v);
}
const P=[2,1,0,5,4,3], refl=w=>{const u=[];for(let d=0;d<6;d++)u[P[d]]=P[+w[d]];return u.join("");};
const expected=[], add=(a,b,c)=>expected.push((120*Id(a)+Id(b))+":"+(120*Id(b)+Id(c)));
const cyc=w=>w.forEach((x,i)=>add(x,w[(i+1)%w.length],w[(i+2)%w.length]));
if(!s){const w=["123450","203514","241530"];cyc(w);cyc(w.slice().reverse().map(refl));}
else{
  cyc(["301452","125034"]);
  const w=["203514","305214","143052","140253"];
  for(let z=0;z<16;z++){
    const a=w[(z>>2)&3], b=w[(z>>1)&3], c=w[z&3];
    add(a,b,c);add(refl(c),refl(b),refl(a));
  }
}
if(actual.sort().join()!==expected.sort().join())throw Error("tight graph");
~~~

Direct lifted face walks additionally verified the binary family's voltage for all 8,128 binary arrays at widths 6 through 12. The all-width formula uses the monotone local rule, not extrapolation.
