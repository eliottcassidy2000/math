# Twelve positions is the first grid with the full eighteen-read obstruction

The smallest regular circle grid on which ten named marks need **18 fixed chord reads** is the 12-position grid. On the 10- and 11-position grids there are explicit 17-read banks. The claim is about the smallest N≥10 with the full worst-case bound, not monotonicity as the grid size N varies.

## The two smaller grids

On the 10-position grid all positions are occupied. Query the wheel except one spoke. The missing anchor distance is uniquely inferred by multiset subtraction: the complete distance histogram from the anchor has two copies of 1, 2, 3 and 4, and one copy of 5. Knowing every unsigned anchor distance, the rim comparisons reconstruct signs after dropping the antipode, since a cycle with one vertex removed remains connected. This also explains the same saving whenever a regular grid is fully occupied.

On the 11-position grid query the wheel except one rim edge. No antipodal vertex exists in an odd grid, so the resulting rim path connects all unresolved signs. This works on any odd grid with at least ten positions.

## Twelve positions suffice

For minimum degree at least three, run the [17-edge degree-profile census](https://github.com/eliottcassidy2000/math/blob/09f6c8bd1f253c36b4a629d0c2ae3281ccfb1a71/research/riemann-dark-circle-ten-mark-exact-fixed-bank.md) with the following stronger cut filter. Require a two-row grid and reject cuts with a shore of size three in which all three labels of that shore belong to separate mixed components and at least two of those components have profile (1,2) measured from the small shore. Every one of the 1,178,513 candidate banks passes this stronger filter, meaning each has a cut *not* rejected.

In the [exact packing formula](https://github.com/eliottcassidy2000/math/blob/438a277a52ac64b7273540b621e6863d3d1f75ae/research/riemann-dark-circle-two-row-compression-sixteen-grid.md), the mixed components need at most three columns. If both shores have size at most six, three columns suffice overall. Otherwise the small shore has size two or three. It can use at most two mixed columns: for size two this is automatic, and for size three the only way to need three mixed columns is the profile excluded by the filter. Hence the necessary four packing columns can be chosen with two containing only labels of the large shore.

In the 12-grid set x=j−3r+6e and y=j+3r+6e modulo 12, where r=0,1 is the row, j is the column value modulo 6 and e is 0 or 1 for a possible second cell occupant. For three or fewer columns use j in {0,1,2}. For four columns use {0,3,1,2}, putting the two pure large-shore columns at 0 and 3. The only possible cross-row collisions come from column values differing by 3 modulo 6, so none occur. Within one row columns have different residues and the two lifts in a cell are distinct. Every requested pair agrees because y−x depends only on the row and y+x only on the column. Both partitions are nonconstant, ruling out congruence.

Banks of minimum degree at most two fail by the elementary reflection of one label around its at most two opposite neighbors; there is room to leave that label's reflection unoccupied. Thus every 17-read bank fails on 12 positions. The wheel gives the matching 18-read upper bound. This is an exact threshold in the finite spectral model, attainable on a 24-site alternating clock (with a unique silent mass if one wants least material period 24).

## Exact replay

The quick cubic-pair filter supplies a two-vertex shore, so its shortcut already meets the stronger rule. The returned pass count means survival as a prospective identifying bank, not passing the ambiguity filter; it is zero in every profile.

```js

function ambiguity(n,E){
 const N=1<<n, all=N-1, nb=Array(n).fill(0), pop=Array(N).fill(0), id=new Map();
 for(let i=0;i<n;i++)id.set(1<<i,i);
 for(let i=1;i<N;i++)pop[i]=pop[i>>1]+(i&1);
 for(let [i,j] of E){nb[i]|=1<<j;nb[j]|=1<<i}
 const A=E.some(([i,j])=>pop[nb[i]]===3&&pop[nb[j]]===3&&pop[nb[i]&nb[j]]!==1);if(A)return true;

 function valid(parts){
  const a=parts[0],b=parts[1],p=pop[a]<=pop[b]?a:b;let rest=all,components=0,c12=0,c11=0;
  const nb2=nb.map((B,i)=>B&(a&(1<<i)?b:a));
  while(rest){
   let c=0,f=rest&-rest;rest^=f;components++;
   while(f){const v=f&-f;f^=v;c|=v;let i=id.get(v),z=nb2[i]&rest;f|=z;rest^=z}
   let da=pop[p&c],db=pop[(all^p)&c];if(da>2||db>2)return false;
   c12+=Number(da===1&&db===2);c11+=Number(da===1&&db===1);
  }
  return components>1&&!(pop[p]===3&&c12>=2&&c12+c11===3);
 }
 for(let a=1;a<N-1;a+=2)if(valid([a,all^a]))return true;
 const parts=[];
 function walk(i){
  if(i===n)return parts.length>2&&valid(parts);
  const bit=1<<i;
  for(let k=0;k<parts.length;k++){parts[k]|=bit;const yes=walk(i+1);parts[k]^=bit;if(yes)return true}
  parts.push(bit);const yes=walk(i+1);parts.pop();return yes
 }
 return false;
}
function search(D){
 let n=D.length,E=[],ct=0,pass=0,ex;
 const d=D.slice(), target=D.reduce((a,b)=>a+b)/2;
 function row(i){
   while(i<n&&d[i]===0)i++;
   if(i===n){ct++;if(!ambiguity(n,E)){pass++;ex??=E.map(e=>e.slice())}return}
   let c=d[i];if(c<0)return;d[i]=0;
   function pick(j,k){
     if(k===0){row(i+1);return}
     for(;j<=n-k;j++)if(d[j]){d[j]--;E.push([i,j]);pick(j+1,k-1);E.pop();d[j]++}
   }
   pick(i+1,c);d[i]=c;
 }
 // By relabeling, it suffices that the first vertex has the specified number of neighbors in each other degree class.
 let groups=[...new Set(D.slice(1))].map(x=>D.map((y,i)=>x===y&&i>0?i:0).filter(Boolean));
 function first(g,k){
   if(g>=groups.length){if(!k)row(1);return}
   for(let m=0;m<=Math.min(k,groups[g].length);m++){
     let ends=groups[g].slice(0,m);for(let j of ends){d[j]--;E.push([0,j])}
     first(g+1,k-m);
     for(let j of ends){d[j]++;E.pop()}
   }
 }
 d[0]=0;first(0,D[0]);
 return {D,ct,pass,ex};
}

for(let D of [[7],[6,4],[5,5],[5,4,4],[4,4,4,4]])console.log(search([...D,...Array(10-D.length).fill(3)]));
```
