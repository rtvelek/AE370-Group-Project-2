import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from results import cases,crossing
data=np.load('curves.npz')
t,V=data['t'],data['V']
S=V/V[:,0,None]
c=canvas.Canvas('wake-mixing.pdf',pagesize=(680,266))
ink='#172d40'
colors=['#233954','#008279','#ad4b12','#7350a1']
def label(x,y,s,align='center',font='Helvetica',size=11,color=ink):
    c.setFillColor(HexColor(color))
    c.setFont(font,size)
    {'center':c.drawCentredString,'left':c.drawString,'right':c.drawRightString}[align](x,y,str(s))
def path(xs,ys,color,width=1.7,dash=[]):
    c.setStrokeColor(HexColor(color)); c.setLineWidth(width); c.setDash(dash)
    p=c.beginPath(); p.moveTo(xs[0],ys[0])
    for x,y in zip(xs[1:],ys[1:]): p.lineTo(x,y)
    c.drawPath(p)
for k,base in enumerate([48,392]):
    X=lambda x:base+264*x/[100,3][k]
    Y=lambda y:45+162*(y-[.2,10][k])/[.8,30][k]
    label(base,247,['(a)   Wake strength over time','(b)   Time to reach half strength'][k],'left','Helvetica-Bold',13)
    for y in [[.2,.4,.6,.8,1],[10,20,30,40]][k]:
        path([base,base+264],[Y(y)]*2,'#d8dfe5',.65)
        label(base-7,Y(y)-4,y,'right')
    for x in [range(0,101,20),range(4)][k]: label(X(x),29,x)
    path([base,base,base+264],[207,45,45],ink,.8)
    label(base+132,9,['Time (s)','Diffusivity variation, alpha'][k])
    c.saveState(); c.translate(base-33,126); c.rotate(90)
    label(0,0,['Normalized peak velocity','Half-decay time (s)'][k]); c.restoreState()
    if k==0:
        path([base,base+264],[Y(.5)]*2,'#707980',1,[4,3])
        for j,i in enumerate([0,2,5,8]):
            path(X(t[:2001:4]),Y(S[i,:2001:4]),colors[j])
            c.setFillColor(HexColor(colors[j])); c.circle(X(crossing(t,S[i],.5)),Y(.5),3,fill=1,stroke=0)
            a=base+69*j
            path([a,a+14],[225]*2,colors[j])
            label(a+18,221,'α = '+str(j),'left','Helvetica',10)
    else:
        for j,ids in enumerate([[0,1,4,7],[0,2,5,8],[0,3,6,9]]):
            ys=[Y(crossing(t,S[i],.5)) for i in ids]
            path([X(i) for i in range(4)],ys,colors[j],1.8)
            for i,y in enumerate(ys):
                c.setFillColor(HexColor(colors[j])); c.circle(X(i),y,3,fill=1,stroke=0)
            a=base+j*90
            path([a,a+14],[225]*2,colors[j])
            label(a+18,221,'length '+str([5,10,20][j])+' m','left','Helvetica',10)
c.save()
