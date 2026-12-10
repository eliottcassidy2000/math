# One 21-cycle plus the origin: a rotation-invariant 22-site blocker

The 22-site bound admits a symmetric realization. Use $\mathbb F_8=\mathbb F_2[\alpha]/(\alpha^3+\alpha+1)$, write elements as binary coefficients, and take the three directions $(1,2,7),(2,7,1),(7,1,2)$. Use every scalar multiple of each direction. The three lines are cyclic rotations. Removing the common origin leaves a **single orbit of length 21** under $(x,y,z)\mapsto(\alpha y,\alpha z,\alpha x)$: the independent order-seven scaling and order-three rotation commute, and the direction has three distinct projective rotations.

A box is specified by nonzero normals $u,v,w$ and three trace bits. By common scaling it suffices to take $w=1$. The image of a line in three bits is a linear subspace. Among the 49 normalized pairs $(u,v)$, all but three have a full-rank line. The exceptions in binary-coefficient notation are $(3,4),(5,6),(7,2)$. For each, the three line images are exactly the equality planes $b_1=b_2$, $b_2=b_3$, $b_1=b_3$, in rotating order. Any binary triple has two equal entries, proving coverage. The origin is not redundant: removing it misses only the all-zero output at $(u,v)\in\{(1,1),(2,3),(4,5),(6,7)\}$. Undoing the normal scaling gives 28 boxes hit only at the origin.

The entire trace check is reproduced below. It is a symmetric alternative to Euler's three-line placement, not a smaller blocker. The lower bound for general trusted sets leaves 21 or 22, while [the whole-field-line case](slack_seminar_three_line_plane_box_blocker_optimal_20261210.md) is now sharp.

```js
function mul(a,b){
  let z=0;
  while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&8)a^=11;}
  return z;
}
function tr(a){const b=mul(a,a);return a^b^mul(b,b);}
const D=[[1,2,7],[2,7,1],[7,1,2]], exceptions=[], origin=[];
for(let u=1;u<8;u++)for(let v=1;v<8;v++){
  const m=D.map(([a,b,c])=>{
    let bits=0;
    for(let t=1;t<8;t++)
      bits|=1<<(4*tr(mul(mul(a,u),t))+2*tr(mul(mul(b,v),t))+tr(mul(c,t)));
    return bits;
  });
  const bare=m[0]|m[1]|m[2];
  if((bare|1)!==255)throw Error("uncovered box");
  if(bare===254)origin.push([u,v]);
  if(!m.some(m=>((m|1)===255)))exceptions.push([u,v,m.map(x=>x|1)]);
}
console.log({exceptions,origin});
```
