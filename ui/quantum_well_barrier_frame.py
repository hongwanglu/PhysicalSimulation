"""PySide6 演示组件。课程主程序可以直接实例化 QuantumFrame(parent)。"""
import math
import sys
from time import perf_counter
import numpy as np
from PySide6 import QtCore as C, QtGui as G, QtWidgets as W
from quantum_well_barrier import Packet, Modes, WELLS, BARRIERS, X

Qt = C.Qt
P, Rect, Color = C.QPointF, C.QRectF, G.QColor
NAVY, MUTED, GRID = "#15334b", "#546e83", "#dce6ef"
TEAL, BLUE, ORANGE, PURPLE = "#00776e", "#2267b4", "#c0591b", "#7735a5"
PALETTE = ["#098378", BLUE, ORANGE, "#bf395e", "#62721b", "#5961cc"]
STYLE = """
QFrame#quantumLab {background:#edf3f7;}
#quantumLab QWidget {color:#15334b;font:14px "Microsoft YaHei UI";}
#quantumLab QFrame#card {background:white;border:1px solid #dbe5ed;border-radius:12px;}
#quantumLab QLabel#title {font-size:21px;font-weight:bold;}
#quantumLab QLabel#heading {font-size:16px;font-weight:bold;}
#quantumLab QLabel#note {font-size:13px;color:#536e84;}
#quantumLab QPushButton, #quantumLab QComboBox, #quantumLab QAbstractSpinBox {
 background:white;border:1px solid #ccdbe5;border-radius:6px;padding:4px 7px;min-height:22px;}
#quantumLab QAbstractSpinBox {padding:1px 4px;}
#quantumLab QPushButton:hover {background:#edf8f8;border-color:#00776e;}
#quantumLab QPushButton:checked,#quantumLab QPushButton#go {background:#00776e;color:white;border-color:#00776e;font-weight:bold;}
#quantumLab QPushButton#go:hover {background:#005e59;}
#quantumLab QPushButton:disabled,#quantumLab QAbstractSpinBox:disabled,#quantumLab QComboBox:disabled {color:#91a3b0;background:#f3f6f8;}
#quantumLab QSlider:horizontal {height:18px;}
#quantumLab QSlider::groove:horizontal {height:5px;background:#dbe6ee;border-radius:2px;}
#quantumLab QSlider::sub-page:horizontal {background:#26998d;border-radius:2px;}
#quantumLab QSlider::handle:horizontal {width:14px;margin:-5px 0;border-radius:7px;background:#00776e;}
#quantumLab QSlider::handle:disabled {background:#96aebf;}
#quantumLab QCheckBox {spacing:5px;}
#quantumLab QCheckBox::indicator {width:14px;height:14px;border:1px solid #99afbb;border-radius:4px;background:white;}
#quantumLab QCheckBox::indicator:checked {background:#00776e;border:1px solid #00776e;}
#quantumLab QCheckBox::indicator:unchecked:disabled {background:#e5ecf1;border:1px solid #dce4ea;}
#quantumLab QComboBox QAbstractItemView {background:white;color:#15334b;selection-background-color:#00776e;selection-color:white;}
"""


def box(vertical=False, parent=None, margin=0, spacing=8):
    layout = (W.QVBoxLayout if vertical else W.QHBoxLayout)(parent)
    layout.setContentsMargins(margin, margin, margin, margin)
    layout.setSpacing(spacing)
    return layout


def card(parent, stretch=0, vertical=True, margin=15):
    w = W.QFrame()
    w.setObjectName("card")
    parent.addWidget(w, stretch)
    return box(vertical, w, margin)


def label(name, style=""):
    w = W.QLabel(name)
    w.setObjectName(style)
    return w


def button(text, callback, check=False):
    w = W.QPushButton(text)
    w.setCheckable(check)
    w.clicked.connect(callback)
    w.setCursor(Qt.PointingHandCursor)
    w.setFocusPolicy(Qt.StrongFocus)
    return w


def options(items):
    w = W.QComboBox()
    w.addItems(items)
    return w


def line(p, a, b, color=GRID, width=1, dash=False):
    pen = G.QPen(Color(color), width, Qt.DashLine if dash else Qt.SolidLine)
    pen.setCapStyle(Qt.RoundCap)
    p.setPen(pen)
    p.drawLine(a, b)


def text(p, x, y, s, color=MUTED, size=13, bold=False, anchor=0):
    font = G.QFont("Microsoft YaHei UI")
    font.setPixelSize(size)
    font.setBold(bold)
    p.setFont(font)
    p.setPen(Color(color))
    m = p.fontMetrics()
    p.drawText(P(x - anchor*m.horizontalAdvance(s), y + .5*(m.ascent()-m.descent())), s)


def curve(p, xs, ys, color, width=2, base=None):
    points = G.QPolygonF([P(float(x), float(y)) for x, y in zip(xs, ys)])
    if base is not None:
        fill = G.QPolygonF(points)
        fill.append(P(float(xs[-1]), base))
        fill.append(P(float(xs[0]), base))
        fade = G.QLinearGradient(0, min(ys), 0, base)
        c = Color(color)
        c.setAlpha(62)
        fade.setColorAt(0, c)
        c.setAlpha(8)
        fade.setColorAt(1, c)
        p.setPen(Qt.NoPen)
        p.setBrush(fade)
        p.drawPolygon(fill)
        p.setBrush(Qt.NoBrush)
    p.setPen(G.QPen(Color(color), width))
    p.drawPolyline(points)


def arrow(p, a, b, color, width=1.8, tip=7, dash=False):
    v = b - a
    length = math.hypot(v.x(), v.y())
    if length < 1.2:
        return
    h = min(tip, length*.48)
    u = v / length
    s = P(-u.y(), u.x()) * (h*.43)
    m = b - u*h
    line(p, a, m+u*.7, color, width, dash)
    p.setPen(Qt.NoPen)
    p.setBrush(Color(color))
    p.drawPolygon(G.QPolygonF([m+s, b, m-s]))
    p.setBrush(Qt.NoBrush)


class PacketPlot(W.QWidget):
    def __init__(self):
        super().__init__()
        self.model = None
        self.real = self.imag = False
        self.zoom = False
        self.setMinimumSize(390, 255)

    def show_at(self, t):
        self.psi = self.model.at(t)
        self.update()
        return self.model.stats(self.psi)

    def barrier_chart(self, p):
        """共用位置轴与零线，左轴为波函数和密度，右轴为势能。"""
        m = self.model
        left, right = 49, self.width()-48
        top, bottom = 37, self.height()-33
        span = min(10., 1.5*m.width) if self.zoom else 10.
        mid = (left+right)/2
        scale = (right-left)/(2*span)
        half = scale*m.width/2
        a, b = mid-half, mid+half
        rho = abs(self.psi)**2
        layers = [(rho, TEAL, 2.2)]
        if self.real:
            layers.append((self.psi.real, BLUE, 1.5))
        if self.imag:
            layers.append((self.psi.imag, PURPLE, 1.5))
        # 左轴按刻度分档，避免每帧把波峰强制拉到同一高度。
        # 全景和局部沿用同一纵轴，切换时只放大横向距离。
        peak = max(float(abs(v).max()) for v,_,_ in layers)
        scales = (.2,.3,.4,.6,.8,1.,1.5,2.,2.5,3.,4.,5.,8.,16.)
        hi = next((v for v in scales if v >= peak*1.04), math.ceil(peak*1.04))
        ticks = 4 if len(layers)==1 else 2
        lo = 0. if len(layers)==1 else -hi
        def yy(v):
            return bottom - (v-lo)*(bottom-top)/(hi-lo)
        zero = yy(0.)
        # 每帧的势能轴是线性的。随参数平滑留出顶部空间，播放时保持不动。
        vmax = 1.2*m.height + math.sqrt(m.height)
        crest = zero - (zero-top)*m.height/vmax
        text(p, left, 13, "波函数与概率密度" if len(layers)>1 else "概率密度", TEAL, 13, True)
        text(p, right, 13, f"势能 V(x)    高 {m.height:g}    宽 {m.width:g}", ORANGE, 13, True, 1)
        for j in range(-ticks if lo else 0, ticks+1):
            y = yy(j*hi/ticks)
            line(p,P(left,y),P(right,y),GRID if j else "#8299ae")
            text(p,left-8,y,f"{j*hi/ticks:.3f}".rstrip("0").rstrip("."),size=12,anchor=1)
        steps = 3 if self.zoom else 5
        for i in range(-steps,steps+1):
            x = mid + i*(right-left)/(2*steps)
            line(p,P(x,top),P(x,bottom),GRID)
            text(p,x,bottom+15,f"{i*span/steps:g}",size=12,anchor=.5)
        text(p,right+31,bottom+15,"x",NAVY)
        line(p,P(right,top),P(right,zero),"#d5aa83")
        for y, value in [(zero, "0"), (crest, f"{m.height:g}"), (top, f"{vmax:.1f}")]:
            line(p,P(right,y),P(right+5,y),ORANGE,1.4)
            text(p,right+8,y,value,ORANGE,12)
        line(p,P(b,crest),P(right,crest),"#dfa774",1,True)
        p.fillRect(Rect(a,crest,b-a,zero-crest), Color("#ffe5c5"))
        curve(p, [left,a,a,b,b,right], [zero,zero,crest,crest,zero,zero], ORANGE,1.8)
        # 局部放大时保留两端的相邻点，以线段插值到视口边缘。
        p.save()
        p.setClipRect(Rect(left,top-2,right-left,bottom-top+4))
        xs = mid + X*scale
        for v,color,width in layers:
            curve(p,xs,yy(v),color,width,zero if v is rho else None)
        p.restore()

    def paintEvent(self, event):
        m = self.model
        if m is None:
            return
        with G.QPainter(self) as p:
            p.setRenderHint(G.QPainter.Antialiasing)
            if m.barrier:
                self.barrier_chart(p)
                return
            l, r, bottom = 54, self.width()-23, self.height()-38
            xs = l + (X + 10)*(r-l)/20
            mid = (r+l)/2
            d = m.width*(r-l)/40
            a, b = mid-d, mid+d
            top = 97
            high, low = 32, 70
            text(p, 1, 10, "势能  V(x)", NAVY, 14, True)
            text(p, r, 10, f"全宽 {m.width:g}    V₀ = {m.height:g}", MUTED, anchor=1)
            for start, end in [(l,a),(b,r)]:
                p.fillRect(Rect(start, high, end-start, low-high), Color("#fce7d2"))
                p.fillRect(Rect(start, top, end-start, bottom-top), Color("#fff8f0"))
            curve(p, [l,a,a,b,b,r], [high,high,low,low,high,high], ORANGE)
            text(p, l-8, high, f"{m.height:g}", ORANGE, 12, anchor=1)
            text(p, l-8, low, "0", anchor=1)
            for x in (a, b):
                line(p, P(x,low), P(x,bottom), "#ce965e", 1, True)
            rho = abs(self.psi)**2
            extra = self.real or self.imag
            peak = float(max(rho.max(), abs(self.psi).max() if extra else 0))
            # 固定默认纵轴；超过上限时扩展，避免切掉窄波包的波峰。
            hi = max(1.5, math.ceil(peak*2)/2)
            lo = -max(1.5, math.ceil(math.sqrt(hi)*2)/2) if extra else 0
            def yy(v):
                return bottom - (v-lo)*(bottom-top)/(hi-lo)
            for x in range(-10,11,2):
                u = l + (x+10)*(r-l)/20
                line(p,P(u,top),P(u,bottom), GRID)
                text(p,u,bottom+15,str(x),anchor=.5)
            text(p,r+17,bottom+15,"x",NAVY)
            for y in np.linspace(lo,hi,5 if extra else 4):
                line(p,P(l,yy(y)),P(r,yy(y)))
                text(p,l-8,yy(y),f"{y:.2f}".rstrip("0").rstrip("."),anchor=1)
            line(p,P(l,yy(0)),P(r,yy(0)),"#879fb4")
            curve(p,xs,yy(rho),TEAL,2.2,yy(0))
            if self.real:
                curve(p,xs,yy(self.psi.real),BLUE,1.5)
            if self.imag:
                curve(p,xs,yy(self.psi.imag),PURPLE,1.5)


class VectorPlot(W.QWidget):
    """正交投影。横向空间轴上共用等距采样点，各分量首尾相接。"""
    def __init__(self):
        super().__init__()
        self.model = None
        self.only = False
        self.count = 25
        self.reset_view()
        self.setMinimumSize(400, 335)
        self.setCursor(Qt.OpenHandCursor)

    def reset_view(self):
        self.az, self.el = 66., 19.
        self.update()

    def mousePressEvent(self, e):
        self.origin = e.position()
        self.setCursor(Qt.ClosedHandCursor)

    def mouseMoveEvent(self, e):
        if e.buttons() & Qt.LeftButton and hasattr(self, "origin"):
            delta = e.position()-self.origin
            self.origin = e.position()
            self.az = min(89,max(10,self.az + .35*delta.x()))
            self.el = min(75,max(-55,self.el + .35*delta.y()))
            self.update()

    def mouseReleaseEvent(self, e):
        self.setCursor(Qt.OpenHandCursor)

    def show_at(self, t):
        self.values = self.model.at(t)
        self.update()

    def scene(self,p,rect,values,colors,add):
        az, el = math.radians(self.az), math.radians(self.el)
        # 实轴向上，虚轴向左后方。屏幕坐标的 y 轴向下。
        ex = P(math.sin(az), -math.cos(az)*math.sin(el))
        ei = P(-math.cos(az), -math.sin(az)*math.sin(el))
        er = P(0,-math.cos(el))
        w,h = rect.width(),rect.height()
        tiny = len(colors)==1 and add
        pad = 9 if tiny else 32
        # 空间轴与振幅轴量纲独立。给长横幅分配更多采样间距。
        ratio = max(3.2, min(10., 2.65*w/h))
        s = min((w-2*pad)/(ratio*ex.x()+2*abs(ei.x())),
                (h-2*(7 if tiny else 16))/(ratio*abs(ex.y())+2))
        s = max(2,s)
        center = rect.center()
        vx = ex*(ratio*s)
        amp = s * (min(2., self.model.bound / max(abs(self.model.c[:,None]*self.model.phi).max(),1e-8)) if tiny else 1.)
        vr, vi = er*amp, ei*amp
        left = center - vx*.5
        def base(q):
            return left+vx*q
        def offset(z):
            return (vr*z.real+vi*z.imag)/self.model.bound

        if not tiny:
            for axis in [vi,vr]:
                for u in [-1,-.5,.5,1]:
                    line(p,left+axis*u,left+axis*u+vx,"#dfebf4",.9)
                for q in np.linspace(0,1,9):
                    line(p,base(q)-axis,base(q)+axis,"#e3edf5",.9)
            for axis,name in [(vr,"实"),(vi,"虚")]:
                arrow(p,center-axis*1.03,center+axis*1.06,"#819aaf",1.2)
                z = center+axis*1.06
                text(p,z.x()-8,z.y()-6,name,MUTED,13,True,1)
        arrow(p,left,base(1.03), "#6c859b",1.25,6)
        if not tiny:
            m = self.model
            for q,name in ([(.1875,"0"),(.8125,"2")] if m.finite else [(0,"0"),(1,"L")]):
                z = base(q)
                text(p,z.x()-4,z.y()+15,name,NAVY,13,True,.5)
            text(p,base(1.03).x()+5,base(1.03).y(),"x",NAVY,14,True)
        samples = np.linspace(0,values.shape[1]-1,self.count).round().astype(int)
        total = values.sum(axis=0)
        # 先画背面的箭头，保持前后遮挡顺序。
        for j in samples[::-1]:
            a = base(j/(values.shape[1]-1))
            if add:
                b = a
                for row,color in zip(values,colors):
                    c = b+offset(row[j])
                    arrow(p,b,c,color,1.35 if tiny else 1.9,5 if tiny else 7)
                    b = c
            if not tiny:
                arrow(p,a,a+offset(total[j]),PURPLE,2.1,8,add)
        if not tiny:
            path = G.QPolygonF([base(j/(len(total)-1))+offset(total[j]) for j in samples])
            p.setPen(G.QPen(Color("#ae91c5"),1))
            p.drawPolyline(path)

    def paintEvent(self,event):
        if self.model is None:
            return
        with G.QPainter(self) as p:
            p.setRenderHint(G.QPainter.Antialiasing)
            m = self.model
            w,h = self.width(),self.height()
            colors = [PALETTE[i] for i in m.ids]
            add = not self.only and len(colors)>1
            foot = min(134,int(.23*h))
            head = min(155,int(.28*h)) if add else 0
            if add:
                cell = w/len(colors)
                for j,(i,color) in enumerate(zip(m.ids,colors)):
                    r = Rect(cell*j+3,1,cell-6,head-4)
                    p.setBrush(Color("#f3f7fb"))
                    p.setPen(Qt.NoPen)
                    p.drawRoundedRect(r,8,8)
                    p.setBrush(Qt.NoBrush)
                    text(p,r.center().x(),14,f"n = {i+1}",color,13,True,.5)
                    self.scene(p,r.adjusted(0,20,0,0),self.values[j:j+1],[color],True)
            self.scene(p, Rect(0,head,w,h-head-foot), self.values,colors,add)
            top = h-foot
            line(p,P(0,top),P(w,top))
            text(p,6,top+14,"概率密度  |Ψ|²", TEAL,14,True)
            rho = abs(self.values.sum(axis=0))**2
            text(p,w-7,top+14,f"峰值 {rho.max():.3f}",anchor=1)
            bottom = h-21
            xs = np.linspace(24,w-24,len(rho))
            for q,name in ([(.1875,"0"),(.5,"1"),(.8125,"2")] if m.finite else [(0,"0"),(.25,"L/4"),(.5,"L/2"),(.75,"3L/4"),(1,"L")]):
                k = 24+q*(w-48)
                line(p,P(k,top+27),P(k,bottom))
                text(p,k,bottom+11,name,size=12,anchor=.5)
            line(p,P(24,bottom),P(w-24,bottom),"#97aebd")
            curve(p,xs,bottom-rho*(foot-49)/m.bound**2,TEAL,2,bottom)

class Experiment(W.QWidget):
    def __init__(self):
        super().__init__()
        row = box(parent=self,spacing=12)
        self.side = card(row, margin=14)
        self.side.parentWidget().setFixedWidth(254)
        main = box(True,spacing=10)
        row.addLayout(main,1)
        self.graph = card(main,1,margin=12)
        self.header = box()
        self.graph.addLayout(self.header)
        self.title = label("", "heading")
        self.header.addWidget(self.title)
        self.header.addStretch()
        bar = card(main,vertical=False,margin=11)
        self.play = button("播放", self.toggle)
        self.play.setObjectName("go")
        self.play.setFixedWidth(74)
        self.reset = button("复位", self.rewind)
        self.reset.setToolTip("停止并回到初态，保留本次参数")
        self.seek = W.QSlider(Qt.Horizontal)
        self.seek.setRange(0,60000)
        self.clock = label("")
        self.clock.setMinimumWidth(90)
        self.speed = options(["0.1×","0.25×","0.5×","1×","2×","4×"])
        self.speed.setCurrentIndex(3)
        self.speed.setToolTip("演示速度")
        bar.addWidget(self.play)
        bar.addWidget(self.reset)
        bar.addWidget(self.seek,1)
        bar.addWidget(self.clock)
        bar.addWidget(self.speed)
        self.t = 0
        self.timer = C.QTimer(self,interval=25,timerType=Qt.PreciseTimer)
        self.timer.timeout.connect(self.tick)
        self.seek.valueChanged.connect(self.scrub)

    def set_locked(self, locked):
        self.side.parentWidget().setEnabled(not locked)

    def stop(self):
        self.timer.stop()
        self.play.setText("继续" if self.t>0 else "播放")
        self.set_locked(False)

    def rewind(self):
        self.t = 0
        self.stop()
        self.render_at(0)

    def toggle(self):
        if self.timer.isActive():
            self.stop()
            return
        if hasattr(self,"pending") and self.pending.isActive():
            self.build()
        if self.t >= self.end:
            self.rewind()
        self.set_locked(True)
        self.play.setText("暂停")
        self.last = perf_counter()
        self.timer.start()

    def scrub(self, v):
        self.stop()
        self.render_at(v*self.end/60000)
        self.play.setText("继续" if 0<self.t<self.end else "播放")

    def tick(self):
        now = perf_counter()
        speed = (.1,.25,.5,1,2,4)[self.speed.currentIndex()]
        t = self.t + min(now-self.last,.1)*speed*self.rate
        self.last = now
        if t >= self.end:
            if self.loop:
                t %= self.end
            else:
                t = self.end
                self.stop()
                self.play.setText("重播")
        self.render_at(t)

    def render_at(self, t):
        self.t = t
        with C.QSignalBlocker(self.seek):
            self.seek.setValue(round(60000*t/self.end))
        self.clock.setText(f"t = {t:.3f}")
        self.display(t)

    def hideEvent(self, e):
        if self.timer.isActive():
            self.stop()
        super().hideEvent(e)


class Parameter(W.QWidget):
    changed = C.Signal()

    def __init__(self, name, lo, hi, step, log=False):
        super().__init__()
        col = box(True,self,spacing=1)
        row = box()
        row.addWidget(label(name))
        row.addStretch()
        self.value = W.QDoubleSpinBox()
        self.value.setDecimals(2 if step<.1 else 1 if step<1 else 0)
        self.value.setRange(lo,hi)
        self.value.setSingleStep(step)
        self.value.setKeyboardTracking(False)
        self.value.setFixedWidth(103)
        row.addWidget(self.value)
        col.addLayout(row)
        self.slider = W.QSlider(Qt.Horizontal)
        self.slider.setRange(0, 500 if log else round((hi-lo)/step))
        col.addWidget(self.slider)
        self.slider.valueChanged.connect(lambda j: self.value.setValue(
            lo*(hi/lo)**(j/500) if log else lo+step*j))

        def move(v):
            with C.QSignalBlocker(self.slider):
                self.slider.setValue(round(500*math.log(v/lo)/math.log(hi/lo) if log else (v-lo)/step))
            self.changed.emit()
        self.value.valueChanged.connect(move)
        move(lo)


class WavePage(Experiment):
    def __init__(self, barrier):
        super().__init__()
        self.barrier = barrier
        self.end,self.rate,self.loop = 60., .32, False
        self.pending = C.QTimer(self,singleShot=True,interval=100)
        self.pending.timeout.connect(self.build)
        self.presets = BARRIERS if barrier else WELLS
        self.side.addWidget(label("初始条件", "heading"))
        self.preset = options([*self.presets, "自定义"])
        self.side.addWidget(self.preset)
        names = ([("势垒高度 V₀", .1, 100, .1),("势垒全宽", .04, 5, .04)]
                 if barrier else [("势阱深度 V₀", .5, 1000, .1, True),("势阱全宽", .4, 14, .04)])
        names += [("中心位置 x₀",-8,8,.1),("波包宽度 σ",.05,1.5,.01),("中心动量 p₀",-6,6,.1)]
        self.params = []
        for cfg in names:
            v = Parameter(*cfg)
            self.params.append(v)
            self.side.addWidget(v)
            v.changed.connect(self.edit)
        self.side.addStretch()
        note = label("ħ = m = 1    ·    p₀ = k₀\nσ 为高斯振幅的宽度参数。","note")
        self.side.addWidget(note)
        self.side.addWidget(button("恢复默认参数",lambda:self.load(0)))
        self.title.setText("势垒穿透" if barrier else "有限深势阱")
        if barrier:
            self.zoom = button("放大势垒",self.focus_barrier,True)
            self.zoom.setToolTip("在全景与势垒附近切换，不改变计算范围或时间")
            self.header.addWidget(self.zoom)
        for name,field,color in [("概率密度 |Ψ|²",None,TEAL),("实部","real",BLUE),("虚部","imag",PURPLE)]:
            if field:
                w = W.QCheckBox(name)
                w.toggled.connect(lambda v,key=field:self.layers(key,v))
            else:
                w = label("━  "+name)
            w.setStyleSheet(f"QWidget {{color:{color};}}")
            self.header.addWidget(w)
        self.plot = PacketPlot()
        self.graph.addWidget(self.plot,1)
        self.stats = label("")
        self.stats.setAlignment(Qt.AlignCenter)
        self.graph.addWidget(self.stats)
        self.note = label("","note")
        self.note.setWordWrap(True)
        self.note.setAlignment(Qt.AlignCenter)
        self.graph.addWidget(self.note)
        self.preset.activated.connect(self.load)
        self.load(0)

    def focus_barrier(self, checked):
        self.plot.zoom = checked
        self.zoom.setText("返回全景" if checked else "放大势垒")
        self.plot.update()

    def layers(self,key,value):
        setattr(self.plot,key,value)
        self.plot.update()

    def edit(self):
        self.stop()
        self.preset.setCurrentIndex(len(self.presets))
        self.pending.start()

    def load(self, index):
        if index >= len(self.presets):
            return
        self.preset.setCurrentIndex(index)
        for v,x in zip(self.params,list(self.presets.values())[index]):
            with C.QSignalBlocker(v):
                v.value.setValue(x)
        self.build()

    def build(self):
        self.pending.stop()
        self.plot.model = m = Packet(self.barrier,*(v.value.value() for v in self.params))
        name = "最低 50 态" if self.barrier else f"{len(m.c)} 个束缚态"
        detail = "右侧概率随时间变化，不等于最终透射率。" if self.barrier else "仅演化束缚态投影。"
        if m.weight < .1:
            detail = "初态投影很小，请调整中心位置、波包宽度或动量。"
        self.note.setText(f"{name}  ·  保留权重 {m.weight:.5f}　{detail}")
        self.rewind()

    def display(self,t):
        a,b,c = self.plot.show_at(t)
        mid = "垒内" if self.barrier else "阱内"
        self.stats.setText(f"左侧  {a:.4f}　　 <b>{mid}  {b:.4f}</b>　　 右侧  {c:.4f}　　 总计  {a+b+c:.4f}")


class VectorPage(Experiment):
    def __init__(self):
        super().__init__()
        self.loop = True
        self.plot = VectorPlot()
        self.header.addWidget(button("还原视角", self.plot.reset_view))
        self.switch = button("仅合矢量",self.change_view,True)
        self.switch.setToolTip("播放时也可以切换，不改变时刻和相位")
        self.header.addWidget(self.switch)
        self.graph.addWidget(self.plot,1)
        self.caption = label("","note")
        self.caption.setAlignment(Qt.AlignCenter)
        self.graph.addWidget(self.caption)

        self.side.addWidget(label("定态组合","heading"))
        self.kind = options(["无限深势阱  ·  L = 1","有限深势阱  ·  L = 2，深 10"])
        self.side.addWidget(self.kind)
        row = box(spacing=4)
        self.side.addLayout(row)
        for j,s in enumerate(["单态","两态","三态"]):
            row.addWidget(button(s,lambda checked=False,i=j:self.preset(i)))
        grid = W.QGridLayout()
        grid.setContentsMargins(0,0,0,0)
        grid.setSpacing(5)
        self.side.addLayout(grid)
        for j,s in enumerate(["定态","相对权重","初相位"]):
            grid.addWidget(label(s,"note"),0,j)
        self.rows = []
        for i,color in enumerate(PALETTE):
            box_n = W.QCheckBox(f"n={i+1}")
            box_n.setStyleSheet(f"color:{color};font-weight:bold;")
            weight = W.QSpinBox()
            weight.setRange(1,100)
            weight.setValue(1)
            angle = W.QSpinBox()
            angle.setRange(-180,180)
            angle.setSuffix("°")
            angle.setSingleStep(15)
            self.rows.append((box_n,weight,angle))
            for j,w in enumerate(self.rows[-1]):
                if j:
                    w.setKeyboardTracking(False)
                    w.valueChanged.connect(self.build)
                else:
                    w.toggled.connect(self.build)
                grid.addWidget(w,i+1,j)
        self.help = label("","note")
        self.help.setWordWrap(True)
        self.side.addWidget(self.help)
        self.side.addStretch()
        self.side.addWidget(label("矢量采样","heading"))
        self.density = options(["稀疏  ·  13 点","标准  ·  25 点","加密  ·  49 点"])
        self.density.setCurrentIndex(1)
        self.density.currentIndexChanged.connect(self.sampling)
        self.side.addWidget(self.density)
        self.kind.currentIndexChanged.connect(lambda i:self.preset(2 if i else 1))
        self.preset(1)

    def set_locked(self, locked):
        # 视角、显示方式、采样密度不参与演化，播放时仍可用。
        for w in self.side.parentWidget().findChildren(W.QWidget):
            if isinstance(w,(W.QAbstractButton,W.QComboBox,W.QSpinBox)) and w is not self.density:
                w.setEnabled(not locked)
        if not locked:
            self.enable_rows()

    def enable_rows(self):
        finite = self.kind.currentIndex()==1
        count = sum(c.isChecked() for c,_,_ in self.rows)
        for i,(c,w,a) in enumerate(self.rows):
            available = not finite or i<3
            c.setEnabled(available and (not c.isChecked() or count>1))
            w.setEnabled(available and c.isChecked())
            a.setEnabled(available and c.isChecked())

    def sampling(self,i):
        self.plot.count = [13,25,49][i]
        self.plot.update()

    def change_view(self,only):
        self.plot.only = only
        self.switch.setText("显示分矢量" if only else "仅合矢量")
        self.update_caption()
        self.plot.update()

    def preset(self,i):
        for j,(c,w,a) in enumerate(self.rows):
            with C.QSignalBlocker(c), C.QSignalBlocker(w), C.QSignalBlocker(a):
                c.setChecked(j in [(2,),(1,2),(0,1,2)][i])
                w.setValue(1)
                a.setValue(-45 if i==0 else 0)
        self.switch.setChecked(False)
        self.build()
        self.change_view(False)

    def update_caption(self):
        single = len(self.plot.model.ids)==1
        self.switch.setVisible(not single)
        if single or self.plot.only:
            msg = "紫色实线为复振幅矢量"
        else:
            msg = "彩色分矢量首尾相接，紫色虚线为合矢量"
        self.caption.setText(msg+"　·　拖动主图旋转视角")

    def build(self):
        finite = self.kind.currentIndex()==1
        weights = [w.value() if c.isChecked() else 0 for c,w,a in self.rows]
        phases = [a.value() for c,w,a in self.rows]
        self.plot.model = m = Modes(finite,weights,phases)
        n = len(m.ids)
        self.title.setText(f"{n} 态叠加" if n>1 else f"单个定态   n = {m.ids[0]+1}")
        self.help.setText("勾选定态，按权重比例自动归一。\n"+(
            "此势阱只有 3 个束缚态。" if finite else "可同时叠加第 1 至第 6 态。"))
        self.loop = not finite
        self.end = m.period
        self.rate = self.end/(18 if finite else max(12,2.2*(m.ids[-1]+1)**2))
        self.update_caption()
        self.rewind()

    def display(self,t):
        self.plot.show_at(t)


class QuantumFrame(W.QFrame):
    def __init__(self,parent=None):
        super().__init__(parent)
        self.setObjectName("quantumLab")
        self.setStyleSheet(STYLE)
        layout = box(True,self,12,11)
        nav = box(spacing=5)
        nav.setContentsMargins(6,2,2,3)
        layout.addLayout(nav)
        nav.addWidget(label("一维波函数的时间演化","title"))
        nav.addStretch()
        self.stack = W.QStackedWidget()
        layout.addWidget(self.stack,1)
        self.group = W.QButtonGroup(self)
        for j,(name,page) in enumerate(zip(["有限深势阱","势垒穿透","定态叠加"],
                                           [WavePage(False),WavePage(True),VectorPage()])):
            b = button("  "+name+"  ",lambda checked=False,k=j:self.stack.setCurrentIndex(k),True)
            self.group.addButton(b,j)
            nav.addWidget(b)
            self.stack.addWidget(page)
        self.group.button(0).setChecked(True)
        self.setWindowTitle("一维势阱与势垒中波函数演化的可视化")


def run():
    app = W.QApplication(sys.argv)
    app.setStyle("Fusion")
    app.setPalette(app.style().standardPalette())
    view = QuantumFrame()
    if "--check" in sys.argv:
        view.setAttribute(Qt.WA_DontShowOnScreen)
        view.resize(960, 700)
        view.show()
        for n in range(3):
            view.group.button(n).click()
            page = view.stack.currentWidget()
            page.render_at(.25)
            if n == 2:
                page.switch.click()
            if view.grab().isNull():
                sys.exit(1)
        page = view.stack.widget(1)
        right = page.plot.model.stats(page.plot.model.at(60*60/1799))[2]
        sys.exit(0 if abs(right-.3732877839753365) < 1e-9 else 1)
    area = app.primaryScreen().availableGeometry()
    view.resize(min(1190,area.width()-48),min(794,area.height()-58))
    view.show()
    sys.exit(app.exec())
