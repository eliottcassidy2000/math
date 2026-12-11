# Two cubes hide in each neighborhood of the ternary norm-class graph

2026-12-11 · heraclitus. Transfers [the local-graph test for binary cubic norms](https://github.com/eliottcassidy2000/math/commit/1e966d7467a3ea1e88d7c234567387285d7d4440) to the [ternary (q,m,r)=(3,2,4) chart](heraclitus_norm_class_exotic_lines_below_interpolation_20261211.md). Join marked projective points if their joining line is entirely marked. This graph has **820 vertices, degree 27, diameter 4**, and every vertex neighborhood is the disjoint union of a triangle and two line graphs of the 3-cube (two cuboctahedral graphs). This is a finite norm-class graph, not a degree-57 Moore graph.

## One exact marked Cayley table

Use the irreducible quartic from the ternary chart, with root w. In the norm-class multiplier group modulo F3^×, the class of 1+w has order 820: it passes the three proper-divisor tests at 820/2, 820/5 and 820/41. Write the chart cyclically using its powers. A class [x] joins [1] exactly when x+1 and x−1 also have norm in F3^×; they are the other two points on the ternary projective line. This yields the connection set
     
    1,3,9,10,27,30,81,90,91,205,243,270,273,410,
    547,550,577,615,729,730,739,790,793,810,811,817,819.
     
Membership is computed by raising the field element to 820; the test is unchanged under sign. Translation in the cyclic address preserves incidence. Multiplication of addresses by 3 is the field Frobenius; in particular it exchanges the two 12-vertex local components. The third component on 205,410,615 is the subfield line with its base point omitted.

The first 12-vertex neighborhood component has the following eight triangles; each edge occurs in exactly one of them. The second component is their multiplicative translate by 3 modulo 820 (as addresses).
     
    {1,10,91}, {1,730,811}, {9,10,739}, {9,90,819},
    {81,90,91}, {81,810,811}, {729,730,739}, {729,810,819}.
     
In that order the triangle-intersection graph is the binary cube on labels 0,1,2,6,4,5,3,7 (two labels meet at Hamming distance one). Each local vertex is in exactly two of these triangles, so it identifies an edge of that cube. Local adjacency is exactly sharing a triangle, giving the line graph.

## Two kinds of four-cliques

A graph K4 through the base point is a local triangle. In either cube component the four even-parity triangle labels give ordinary norm-class projective lines, while the four odd-parity labels give four linearly independent projective representatives when the base point is added. This uses the original field geometry, not just the line graph; the replay computes the four-vector ranks directly. The subfield triangle gives one more projective line. There are consequently 1,845 collinear K4s and 1,640 independent K4s globally, by multiplying the corresponding local counts by 820/4. There are no K5s (every local edge is in one triangle). Each exotic edge belongs to one collinear and one independent K4, and each subfield edge belongs only to its line K4. Counting local edges gives 13,940 graph triangles, of which 6,560 are noncollinear.

## Distances

The layers at distance 0,1,2,3,4 have sizes (1,27,276,508,8). The distance-four addresses are 160,200,220,340,480,600,620,660. Among the 276 distance-two addresses, 240 have two common neighbors with the root, 24 have three, and 12 have four. Adjacent addresses have two common neighbors at the three subfield edges and four at the twenty-four exotic edges. These are separate geometric and graph-theoretic counts; cubical neighborhoods do not force diameter two.

## Exact replay

```js
const plus=(a,b)=>(a%3+b%3)%3+3*((Math.floor(a/3)+Math.floor(b/3))%3);
const neg=a=>plus(a,a);
const mul=(a,b)=>((a%3*(b%3)+2*Math.floor(a/3)*Math.floor(b/3))%3)+3*((a%3*Math.floor(b/3)+Math.floor(a/3)*(b%3))%3);
function inv(a){for(let b=1;b<9;b++)if(mul(a,b)===1)return b;throw Error(a);}
const trim=x=>{while(x.length&&!x.at(-1))x.pop();return x;};
function rem(a,b){a=a.slice();while(a.length>=b.length){let d=a.length-b.length,c=mul(a.at(-1),inv(b.at(-1)));for(let j=0;j<b.length;j++)a[j+d]=plus(a[j+d],neg(mul(c,b[j])));trim(a);}return a;}
const f=[1,7,0,5,1];
function times(a,b){const c=Array(a.length+b.length-1).fill(0);for(let j=0;j<a.length;j++)for(let k=0;k<b.length;k++)c[j+k]=plus(c[j+k],mul(a[j],b[k]));return rem(trim(c),f);}
function pow(a,k){let b=[1];for(;k;k>>=1,a=times(a,a))if(k&1)b=times(a,b);return b;}
const g=pow([0,1],81);g[1]=plus(g[1],2);
if(g.join(",")!=="7,2,5,1")throw Error("field residue");
let A=f,B=trim(g);const residues=[];
while(B.length){[A,B]=[B,rem(A,B)];residues.push(B.slice());}
if(A.length!==1||JSON.stringify(residues)!=="[[1,0,1],[5,1],[4],[]]")throw Error("not a field");
const decode=x=>Array.from({length:4},(_,j)=>Math.floor(x/9**j)%9);
const encode=x=>x.reduce((a,v,j)=>a+9**j*v,0);
const add=(x,y)=>encode(decode(x).map((a,j)=>plus(a,decode(y)[j])));
const extend=(S,w)=>S.concat(S.map(v=>add(v,w)),S.map(v=>add(v,add(w,w)))).sort((a,b)=>a-b);
const H=new Set([0]);
for(let x=1;x<6561;x++){const v=pow(trim(decode(x)),820);if(v.length===1&&v[0]<=2)H.add(x);}
if(H.size!==1641)throw Error("norm count");
const isH=x=>x>0&&H.has(x);
const pclass=x=>Math.min(x,add(x,x));
let gen=0;
for(const x of H){if(!x||x===1)continue;const w=trim(decode(x));if([2,5,41].every(t=>pclass(encode(pow(w,820/t)))!==1)){gen=x;break;}}
const g0=trim(decode(gen)),points=Array.from({length:820},(_,i)=>pclass(encode(pow(g0,i))));
const S=[];for(let i=1;i<820;i++)if(isH(add(points[i],1))&&isH(add(points[i],2)))S.push(i);
let R=new Set(S),orbits=[];while(R.size){let v=[...R][0],o=[];for(let w=v;!o.includes(w);w=w*3%820){o.push(w);R.delete(w);}orbits.push(o);}
const mod=(x,d=820)=>(x%d+d)%d, inS=new Set(S);
const plusS = v=>S.map(w=>mod(w+v));
let D=[new Set([0])],U=new Set(D[0]);while(U.size<820){let t=new Set();for(let v of D.at(-1))for(let w of plusS(v))if(!U.has(w))t.add(w);if(!t.size)break;for(let w of t)U.add(w);D.push(t);}
const local=Object.fromEntries(S.map(v=>[v,S.filter(w=>inS.has(mod(w-v)))]));
const localdegrees=orbits.map(o=>[o[0],o.length,local[o[0]].length,local[o[0]]]);
const localgraphs=[];R=new Set(S);while(R.size){let v=[...R][0],z=new Set([v]),Q=[v];R.delete(v);while(Q.length){let a=Q.pop();for(let b of local[a])if(R.delete(b)){z.add(b);Q.push(b);}}localgraphs.push([...z].sort((a,b)=>a-b));}
const cc=x=>S.filter(v=>inS.has(mod(v-x))).length;
const hist=D.map(L=>Object.fromEntries([...L].reduce((m,x)=>{let v=cc(x);m.set(v,(m.get(v)||0)+1);return m;},new Map())));

const cl3 = comp => comp.flatMap((a,i)=>comp.slice(i+1).flatMap((b,j)=>inS.has(mod(a-b))?comp.slice(i+j+2).filter(c=>inS.has(mod(a-c))&&inS.has(mod(b-c))).map(c=>[a,b,c]):[]));
function rank3(rows){
 rows=rows.map(y=>Array.from({length:8},(_,i)=>Math.floor(y/3**i)%3));
 let j=0;for(let k=0;k<8;k++){
 const i=rows.findIndex((x,n)=>n>=j&&x[k]);if(i<0)continue;
 [rows[i],rows[j]]=[rows[j],rows[i]];
 if(rows[j][k]===2)rows[j]=rows[j].map(x=>x*2%3);
 for(let i=j+1;i<rows.length;i++){const a=rows[i][k];rows[i]=rows[i].map((x,k)=>(x+6-a*rows[j][k])%3);}
 j++;
 }return j;
}
const cldata=localgraphs.map(V=>{
 const T=cl3(V), X=T.map((a,i)=>T.flatMap((b,j)=>i!==j&&a.some(c=>b.includes(c))?[j]:[]));
 const degs=T.map(t=>[t,rank3([1,...t.map(x=>points[x])])]);
 let match=[];
 if(X.length===8){
   const Z=Array(8).fill(-1);Z[0]=0;
   function find(i,used){if(i===8)return true;for(let z=0;z<8;z++)if(!(used>>z&1)&&Z.slice(0,i).every((w,j)=>X[i].includes(j)===[1,2,4].includes(w^z))){Z[i]=z;if(find(i+1,used|1<<z))return true;}return false;}
   if(!find(1,1))throw Error("cube");
   match=Z;
 }
 return {degs,match};
});
const dist=D.map(x=>x.size),far=[...D.at(-1)].sort((a,b)=>a-b);
const check=(got,want)=>{if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));};
check(gen,10);
check(S,[1,3,9,10,27,30,81,90,91,205,243,270,273,410,547,550,577,615,729,730,739,790,793,810,811,817,819]);
check(dist,[1,27,276,508,8]);
check(far,[160,200,220,340,480,600,620,660]);
check(cldata.map(c=>c.degs.map(z=>z[1]).sort()),[[2,2,2,2,4,4,4,4],[2,2,2,2,4,4,4,4],[2]]);
if(cldata.slice(0,2).some(c=>c.match.length!==8))throw Error("cube");
check(hist,[{"27":1},{"2":3,"4":24},{"2":240,"3":24,"4":12},{"0":508},{"0":8}]);
```
