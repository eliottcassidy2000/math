"""Draw the two layers of the modified n=5 quotient from the exact edge lists."""
import json
from pathlib import Path
import xml.etree.ElementTree as ET

DIR = Path(__file__).resolve().parent
data = json.loads((DIR.parent / 'merged_metagraph_black_quotient_bridges_20261020' /
                   'census_n5.json').read_text())
svg = ET.Element('svg', {'xmlns': 'http://www.w3.org/2000/svg', 'viewBox':'0 0 1000 390',
                         'width':'1000','height':'390','role':'img'})
ET.SubElement(svg,'title').text = 'The ten converse-merged classes of five-vertex tournaments'
ET.SubElement(svg,'desc').text = ('Twelve paired black edges in the left panel and eight blue '
    'edges in the right panel. The same labels refer to the same nodes across panels.')
def shape(tag,**attrs):
    return ET.SubElement(svg,tag,{k.replace('_','-'):str(v) for k,v in attrs.items()})
def text(x,y,s,size=16,anchor='middle',bold=False,color='#182635'):
    node=shape('text',x=x,y=y,fill=color,font_family='Arial, sans-serif',font_size=size,
               text_anchor=anchor,font_weight='bold' if bold else 'normal')
    node.text=s

blue='#21649a'
mixed='#202c37'
paired='#975007'
shape('rect',x=0,y=0,width=1000,height=390,fill='white')
text(36,37,'Five-vertex tournament metagraph',24,'start',True)
text(36,66,'12 paired black lines',19,'start',True)
text(534,66,'8 blue lines',19,'start',True)
shape('path',d='M 507 63 V 319',stroke='#c1cbd2',stroke_width=1)
pos_black={3:(111,209),6:(184,130),1:(325,126),5:(392,216),9:(326,286),
           2:(253,209),4:(438,101)}
pos_blue={3:(658,167),5:(761,226),6:(867,167),7:(763,129),9:(763,83),
          1:(569,167),0:(710,292),8:(956,167)}
labels={0:'1ᵀ',1:'9a',2:'10',3:'11',4:'2',5:'9b',6:'13',7:'3',8:'1ᶜ',9:'5'}

def panel(pos,edges,is_blue):
    for i,j,multiplicity in edges:
        assert multiplicity==1
        x,y=pos[i];xx,yy=pos[j]
        double=any(data['nodes'][k]['type']=='NS' for k in (i,j))
        color=blue if is_blue else paired if double else mixed
        args=dict(fill='none',stroke=color,stroke_width=2.5)
        if double: args['stroke_dasharray']='6 4'
        if i==j:
            shape('path',d=f'M {x-8} {y-12} C {x-66} {y-69} {x-78} {y+12} {x-14} {y+5}',**args)
        else:
            shape('line',x1=x,y1=y,x2=xx,y2=yy,**args)
    for i,(x,y) in pos.items():
        typ=data['nodes'][i]['type']
        if typ=='PB':
            shape('rect',x=x-21,y=y-17,width=42,height=34,rx=4,fill='#e8f2fa',
                  stroke=blue,stroke_width=1.8)
        else:
            color=paired if typ=='NS' else mixed
            shape('circle',cx=x,cy=y,r=19,fill='#fff6e6' if typ=='NS' else 'white',
                  stroke=color,stroke_width=1.8)
            if typ=='NS': shape('circle',cx=x,cy=y,r=15.8,fill='none',stroke=color)
        text(x,y+5,labels[i],14,bold=True)
panel(pos_black,data['paired_black_edges'],False)
panel(pos_blue,data['blue_edges'],True)
text(36,336,'Solid black joins two mixed nodes. Dashed ochre joins a mixed node to a converse pair.',15,'start')
text(36,360,'Node labels give tiling mass. 9a has one blue tiling, 9b has three. 1ᵀ is transitive and 1ᶜ has three paths.',15,'start')
ET.indent(svg)
ET.ElementTree(svg).write(DIR/'five_vertex_quotient.svg',encoding='utf-8',xml_declaration=True)
