"""Original isometric line drawing for the page masthead."""
from math import sin,cos,pi
from pathlib import Path
art=[]
def put(s):
    art.append(s)
def path(d,attrs=''):
    put(f'<path d="{d}" {attrs}/>')
def ellipse(x,y,a,b,attrs=''):
    put(f'<ellipse cx="{x}" cy="{y}" rx="{a}" ry="{b}" {attrs}/>')
put('''<svg viewBox="0 0 458 205" xmlns="http://www.w3.org/2000/svg" fill="none" stroke="#92eee3" stroke-width=".92" stroke-linejoin="round" stroke-linecap="round">
<defs>
<linearGradient id="drum" x2="0" y2="1"><stop stop-color="#17736f"/><stop offset=".23" stop-color="#15565c"/><stop offset=".58" stop-color="#0e414d"/><stop offset="1" stop-color="#113c49"/></linearGradient>
<linearGradient id="pipe"><stop stop-color="#246664"/><stop offset=".4" stop-color="#155661"/><stop offset="1" stop-color="#0f3947"/></linearGradient>
</defs>
<g opacity=".44" stroke-width=".7" stroke-dasharray="4 5">''')
for i in range(-4,7):
    path(f'M{30+i*52} 215l510 -185 M{30+i*52} -5l510 185')
put('</g>')
for x,y in [(66,103),(160,20),(380,157),(56,165),(425,62),(244,181),(333,14)]:
    path(f'M{x-4} {y}h8m-4 -4v8')
def pipe(d,width):
    for w,col in [(width+1.6,'#8fe6d6'),(width,'#12414a'),(width*.65,'#185764'),(width*.38,'#21626a'),(.65,'#68b3b0')]:
        path(d,f'stroke-width="{w}" stroke="{col}"')
pipe('M311 105V56Q311 48 322 44L422 8',11)
pipe('M334 125V145Q334 150 341 153L410 178',9)
pipe('M186 121L94 156Q77 162 77 179V209',12)
pipe('M202 87V56Q202 49 194 46L130 23Q122 20 114 23L61 43',13)
for x,y in [(202,64),(311,62),(334,137),(77,190)]:
    for j in [5,3,0,-2]:
        ellipse(x,y+j,11,3.8,'fill="#194c53"')
for x,y in [(195,162),(292,128)]:
    path(f'M{x-27} {y+21}l25 9 23 -8V{y-8}l-24 -7 -24 7Z','fill="url(#pipe)"')
    path(f'M{x-27} {y+16}l25 9 23 -8m-23 13v-32m-25 -6 25 6 23 -6')
    path(f'M{x-23} {y-16}v29l15 5v-26','fill="#124754"')
put('<g transform="translate(166 129) rotate(-19)">')
ellipse(159,0,45,54,'fill="url(#drum)"')
for i in range(2,8):
    ellipse(154+i*5,0,38-i*2.7,54-i**2*.55,'opacity=".45"')
path('M0 -54H159a32 54 0 1 1 0 108H0Z','fill="url(#drum)"')
for y in [-53,-50,-44,-34,-32,-28,-18,-4,12,25,32,37,41,44,47,50,52]:
    path(f'M0 {y} h{159+32*(1-(y/54)**2)**.5:.2f}','opacity=".32" stroke-width=".75"')
for x in [157,151,117,43,33,12,5,0]:
    h=59 if x in (157,151,12,5,0) else 55
    path(f'M{x} -{h}a34 {h} 0 0 1 0 {2*h}', 'stroke-width="1.25"')
    if x in (157,12):
        for i in range(-6,7):
            a=i*pi/14
            ellipse(round(x+35*cos(a),1),round(59*sin(a),1),1.2,1.65,'fill="#6cadac"')
for a,b in [(35,59),(32.5,54.5),(29,49),(26,45)]:
    ellipse(0,0,a,b,'fill="url(#pipe)"')
for i in range(22):
    a=2*pi*i/22
    ellipse(round(33*cos(a),1),round(56*sin(a),1),1.25,1.7)
for i in range(-4,5):
    for j in range(-5,6):
        x=i*5.45
        y=j*8+abs(i%2)*4
        if (x/23)**2+(y/41)**2<=1:
            ellipse(x,y,1.7,2.9,'fill="#123641" stroke-width=".76"')
put('</g>')
for x,y in [(202,79),(311,42)]:
    path(f'M{x-10} {y+8}v-11h20v11q-10 7 -20 0','fill="url(#pipe)"')
    for j in [0,-3]:
        ellipse(x,y+j,14,4.7,'fill="#16555a"')
    path(f'M{x-6} {y-4}v-8m12 0v8','fill="url(#pipe)"')
path('M255 64v-22h7v22q-3 3-7 0Z','fill="url(#pipe)"')
ellipse(258.5,64,10,3.6)
for x in [261,258,255]:
    ellipse(x,34,13,16,'fill="#134957"')
path('M255 35l-5 -7M247 35h-2m10 -10v-3m8 13h2')
ellipse(255,35,1.6,2)
path('M108 101l-10 -4 -28 10m35 -11 6 6 -8 1M343 84l37 -13h38m-38 0v-24M216 181l115 -41m-117 46 3 -9m112 8v-51','opacity=".72"')
for x,y in [(70,107),(418,71),(380,46),(216,181)]:
    ellipse(x,y,1.9,1.9,'fill="#aaffeb"')
put('</svg>')
Path(__file__).resolve().parents[1].joinpath('assets/vessel.svg').write_text(''.join(art))
