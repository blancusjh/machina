"""Offline engraving assets; Pillow is a development dependency only.
Coordinates, texts, and spiral divisions follow the original HTML reference.
System Georgia is rasterized here, not redistributed as a font.
"""
from pathlib import Path
import json, math
from functools import lru_cache
from PIL import Image, ImageDraw, ImageFont
root=Path(__file__).resolve().parent.parent
r=json.loads((root/'assets/antikythera-reference.json').read_text())
p=r['plates']; S=9; W=184*S; H=314*S; TAU=2*math.pi
font_path='/System/Library/Fonts/Supplemental/Georgia.ttf'
@lru_cache(None)
def font(size):return ImageFont.truetype(font_path,max(6,round(size)))
def point(x,y):return ((92+x)*S,(157-y)*S)
def polar(cx,cy,r,a):return (cx-r*math.sin(a),cy-r*math.cos(a))
def rule(im,points,width=.18):ImageDraw.Draw(im).line(points,fill=220,width=max(1,round(width*S)))
def circle(im,cx,cy,r,width=.25):
    ImageDraw.Draw(im).ellipse((cx-r,cy-r,cx+r,cy+r),outline=220,width=max(1,round(width*S)))
def text(im,txt,x,y,size,max_width=0):
    f=font(size*S)
    if max_width and f.getlength(txt)>max_width*S:f=font(size*S*max_width*S/f.getlength(txt))
    ImageDraw.Draw(im).text((x,y),txt,font=f,fill=255,anchor='lm')
def arc(im,txt,cx,cy,r,a,size):
    f=font(size*S); widths=[f.getlength(ch)+.05*size*S for ch in txt];total=sum(widths)
    if total>TAU*r*.9/12:
        f=font(size*S*(TAU*r*.9/12)/total);widths=[f.getlength(ch) for ch in txt];total=sum(widths)
    flip=math.cos(a)<-.05;at=-total/2
    for ch,width in zip(txt,widths):
        mid=at+width/2;at+=width;ai=a+(mid/r if flip else -mid/r)
        stamp=Image.new('L',(max(12,round(width+12)),max(16,round(size*S*2))),0)
        ImageDraw.Draw(stamp).text((stamp.width/2,stamp.height/2),ch,font=f,fill=255,anchor='mm')
        stamp=stamp.rotate(ai*180/math.pi-(180 if flip else 0),resample=Image.Resampling.BICUBIC,expand=True)
        x,y=polar(cx,cy,r,ai);im.paste(stamp,(round(x-stamp.width/2),round(y-stamp.height/2)),stamp)
def border(im):
    d=ImageDraw.Draw(im)
    for inset,width in [(4,.35),(6,.18)]:d.rectangle((inset*S,inset*S,W-inset*S,H-inset*S),outline=220,width=round(width*S))
def front():
    im=Image.new('L',(W,H));border(im);cx,cy=point(0,0)
    for rad in (56.6,57.2,70,52,50.8,30,12,71.6,72.2,83.4):circle(im,cx,cy,rad*S,.2)
    for deg in range(360):
        long=deg%30==0;mid=deg%5==0;a=TAU*deg/360
        rule(im,[polar(cx,cy,57.2*S,a),polar(cx,cy,(70 if long else 60.2 if mid else 59)*S,a)],.32 if long else .16)
    for i,words in enumerate(p['zodiac']):arc(im,words[0],cx,cy,64.8*S,TAU*(i+.5)/12,3.3)
    for deg in range(365):
        long=deg%30==0 or deg==360;mid=deg%5==0;a=TAU*deg/365
        rule(im,[polar(cx,cy,(72.2 if long else 80 if mid else 81.2)*S,a),polar(cx,cy,83.4*S,a)],.32 if long else .15)
    for i,words in enumerate(p['egypt'][:12]):arc(im,words[0],cx,cy,76.2*S,TAU*(i*30+15)/365,3.4)
    arc(im,'ΕΠΑΓ',cx,cy,76.2*S,TAU*362.5/365,2.2)
    for k in range(16):rule(im,[polar(cx,cy,13*S,k*TAU/16),polar(cx,cy,(22 if k%2 else 29)*S,k*TAU/16)],.14)
    for part,y in [('top',146),('bottom',-96)]:
        for i,row in enumerate(p[part]):
            x=4 if i>=4 else -84;px,py=point(x,y-(i%4+1)*6.4)
            text(im,row[0],px,py,3.3);text(im,row[1],px+4.5*S,py,2.6,76)
        rule(im,[point(0,y-1.5),point(0,y-28.16)])
    for y in (95,-95):rule(im,[point(-86,y),point(86,y)],.2)
    return im
mounts={a['body']:a['centre'] for a in r['arbors']};dials={d['name']:d for d in r['dials']}
def back():
    im=Image.new('L',(W,H));border(im)
    def centre(name):
        d=dials[name];x,y=mounts[d['body']];return point(-x,y)
    def angle(name,t):return -TAU*dials[name]['sign']*t
    for name,turns,cells in [('metonic',5,235),('saros',4,223)]:
        cx,cy=centre(name);pitch=28/turns;gw=pitch*.84
        def pt(t,off=0):return polar(cx,cy,(44+28*t/turns+off)*S,angle(name,t))
        for off in (-gw/2,gw/2):rule(im,[pt(i/240,off) for i in range(turns*240+1)],.26)
        for i in range(cells+1):rule(im,[pt(i/cells*turns,-gw/2),pt(i/cells*turns,gw/2)],.14)
        for i in range(cells):
            t=(i+.5)/cells*turns;txt=p['months'][i%12][0][:4]
            if name=='saros':
                k=29.530589/27.212221;F=(8+i*360*k)%360;Ff=(F+180*k)%360
                dn=lambda x:min(x%180,180-x%180)
                txt=('Σ' if dn(Ff)<11 else '')+('Η' if dn(F)<15.4 else '')
            if txt:arc(im,txt,cx,cy,(44+28*t/turns)*S,angle(name,t),2.9 if name=='saros' else 1.55)
        circle(im,cx,cy,(72+gw*.5+1.6)*S,.3)
    for name,sectors in [('games',4),('callippic',4),('exeligmos',3)]:
        cx,cy=centre(name)
        for radius in (12,12*.42):circle(im,cx,cy,radius*S)
        for i in range(sectors):
            a=angle(name,i/sectors);rule(im,[polar(cx,cy,12*.42*S,a),polar(cx,cy,12*S,a)],.25)
            a=angle(name,(i+.5)/sectors)
            if name=='games':
                arc(im,p['games'][i][0][0],cx,cy,9.6*S,a,1.45);arc(im,p['games'][i][1][0],cx,cy,7.2*S,a,1.45)
            else:arc(im,p['numbers'][i] if name=='callippic' else p['exeligmos'][i][0],cx,cy,8.4*S,a,3)
    return im
out=root/'assets/engravings';out.mkdir(exist_ok=True)
for name,im in [('front',front()),('back',back())]:
    # R8, top row first. Simple PGM removes image libraries from the viewer.
    (out/(name+'.pgm')).write_bytes(f'P5\n{im.width} {im.height}\n255\n'.encode()+im.tobytes())
    im.save(out/(name+'-mask.png'))
print('Engravings:',W,'x',H)
