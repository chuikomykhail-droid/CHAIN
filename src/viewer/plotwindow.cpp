#include "plotwindow.h"

#include <SDL3/SDL.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>

// ---------------------------------------------------------------------------
// Пересчёт координат: мир (x, y) <-> экран (пиксели). Всё в одном месте.
// ---------------------------------------------------------------------------
struct PlotWindow::Viewport {
    float left, top, w, h;              // область графика на экране
    double xmin, xmax, ymin, ymax;      // что в неё попадает

    float  sx(double x) const { return (float)(left + (x - xmin) / (xmax - xmin) * w); }
    float  sy(double y) const { return (float)(top + (ymax - y) / (ymax - ymin) * h); }
    double wx(float px) const { return xmin + (px - left) / w * (xmax - xmin); }
    double wy(float py) const { return ymax - (py - top) / h * (ymax - ymin); }
    bool   valid() const { return w > 10 && h > 10; }
};

namespace {

struct Color { Uint8 r, g, b; };

const Color kPalette[] = {
    {58, 58, 58}, {107, 107, 107}, {169, 169, 169},
};

constexpr Color kInk{27, 27, 27};
constexpr Color kGrid{236, 236, 236};
constexpr Color kAxis{200, 200, 200};
constexpr Color kFrame{90, 90, 90};
constexpr Color kText{70, 70, 70};
constexpr Color kRed{200, 35, 35};
constexpr Color kWhite{255, 255, 255};
constexpr float kSupportWidth = 72;
constexpr float kHatch = 16;
constexpr int   kHatchCount = 6;

constexpr float kMarginLeft = 80, kMarginRight = 20, kMarginTop = 30, kMarginBottom = 40;
constexpr float kPointRadius = 6;
constexpr float kHitRadius   = 12;   // радиус "захвата" точки мышью, в пикселях

// "Красивый" шаг сетки: 1, 2 или 5 * 10^k.
double niceStep(double range, int target)
{
    if (range <= 0) return 1.0;
    double raw = range / target;
    double mag = std::pow(10.0, std::floor(std::log10(raw)));
    double f = raw / mag;
    double nice = (f < 1.5) ? 1 : (f < 3.5) ? 2 : (f < 7.5) ? 5 : 10;
    return nice * mag;
}

void formatTick(char* buf, size_t n, double v, double step)
{
    if (std::abs(v) < step * 1e-9) v = 0;  // убрать "-0" и 1e-17
    double a = std::abs(v);
    if (a != 0 && (a >= 1e5 || a < 1e-3))
        std::snprintf(buf, n, "%.2g", v);
    else {
        int dec = std::max(0, (int)-std::floor(std::log10(step)));
        std::snprintf(buf, n, "%.*f", dec, v);
    }
}

void fillCircle(SDL_Renderer* r, float cx, float cy, float rad, Color c)
{
    constexpr int N = 24;
    SDL_Vertex v[N + 1];
    int idx[N * 3];
    SDL_FColor fc{c.r / 255.f, c.g / 255.f, c.b / 255.f, 1.f};
    v[0] = {{cx, cy}, fc, {0, 0}};
    for (int i = 0; i < N; ++i) {
        float a = 2 * SDL_PI_F * i / N;
        v[i + 1] = {{cx + rad * SDL_cosf(a), cy + rad * SDL_sinf(a)}, fc, {0, 0}};
        idx[3 * i] = 0;
        idx[3 * i + 1] = i + 1;
        idx[3 * i + 2] = (i + 1) % N + 1;
    }
    SDL_RenderGeometry(r, nullptr, v, N + 1, idx, N * 3);
}

// Ломаная толщиной width пикселей: каждый отрезок — прямоугольник из двух треугольников,
// в узлах — круги, чтобы стыки были скруглёнными и без щелей.
void drawThickPolyline(SDL_Renderer* r, const SDL_FPoint* p, int n, float width, Color c)
{
    if (width <= 1.5f) {                       // тонкая линия — обычными средствами SDL
        SDL_SetRenderDrawColor(r, c.r, c.g, c.b, 255);
        SDL_RenderLines(r, p, n);
        return;
    }
    const float hw = width / 2;
    const SDL_FColor fc{c.r / 255.f, c.g / 255.f, c.b / 255.f, 1.f};

    std::vector<SDL_Vertex> v;
    std::vector<int> idx;
    v.reserve((size_t)(n - 1) * 4);
    idx.reserve((size_t)(n - 1) * 6);
    for (int i = 0; i + 1 < n; ++i) {
        float dx = p[i + 1].x - p[i].x, dy = p[i + 1].y - p[i].y;
        float len = SDL_sqrtf(dx * dx + dy * dy);
        if (len < 1e-6f) continue;
        float nx = -dy / len * hw, ny = dx / len * hw;   // нормаль длиной hw
        int b = (int)v.size();
        v.push_back({{p[i].x + nx,     p[i].y + ny},     fc, {0, 0}});
        v.push_back({{p[i].x - nx,     p[i].y - ny},     fc, {0, 0}});
        v.push_back({{p[i + 1].x - nx, p[i + 1].y - ny}, fc, {0, 0}});
        v.push_back({{p[i + 1].x + nx, p[i + 1].y + ny}, fc, {0, 0}});
        idx.insert(idx.end(), {b, b + 1, b + 2, b, b + 2, b + 3});
    }
    if (!v.empty())
        SDL_RenderGeometry(r, nullptr, v.data(), (int)v.size(), idx.data(), (int)idx.size());
    if (width > 3)
        for (int i = 0; i < n; ++i) fillCircle(r, p[i].x, p[i].y, hw, c);
}

} // namespace

// ---------------------------------------------------------------------------

PlotWindow::PlotWindow(const std::string& title,
                       double xmin, double xmax, double ymin, double ymax,
                       int width, int height)
    : title_(title)
{
    setRange(xmin, xmax, ymin, ymax);

    if (!SDL_InitSubSystem(SDL_INIT_VIDEO))
        throw std::runtime_error(std::string("SDL_Init failed: ") + SDL_GetError());

    if (!SDL_CreateWindowAndRenderer(title.c_str(), width, height, SDL_WINDOW_RESIZABLE,
                                     &window_, &renderer_)) {
        std::string err = SDL_GetError();
        SDL_QuitSubSystem(SDL_INIT_VIDEO);
        throw std::runtime_error("SDL window failed: " + err);
    }
    SDL_SetRenderVSync(renderer_, 1);
    cursorHand_    = SDL_CreateSystemCursor(SDL_SYSTEM_CURSOR_POINTER);
    cursorDefault_ = SDL_CreateSystemCursor(SDL_SYSTEM_CURSOR_DEFAULT);
}

PlotWindow::~PlotWindow()
{
    if (cursorHand_)    SDL_DestroyCursor(cursorHand_);
    if (cursorDefault_) SDL_DestroyCursor(cursorDefault_);
    SDL_DestroyRenderer(renderer_);
    SDL_DestroyWindow(window_);
    SDL_QuitSubSystem(SDL_INIT_VIDEO);
}

void PlotWindow::setRange(double xmin, double xmax, double ymin, double ymax)
{
    if (!(xmax > xmin) || !(ymax > ymin))
        throw std::invalid_argument("PlotWindow::setRange: need xmax > xmin and ymax > ymin");
    xmin_ = xmin; xmax_ = xmax; ymin_ = ymin; ymax_ = ymax;
}

int PlotWindow::addPoint(Point p, bool draggable)
{
    points_.push_back({p, draggable});
    changed_ = true;
    return (int)points_.size() - 1;
}

Point PlotWindow::point(int id) const { return points_.at(id).p; }

void PlotWindow::setPoint(int id, Point p)
{
    points_.at(id).p = p;
    changed_ = true;
}

void PlotWindow::setPointStyle(int id, PointStyle style)
{
    points_.at(id).style = style;
}

void PlotWindow::setAutoMotion(double amplitude, double k)
{
    autoAmp_ = amplitude;
    autoK_ = k;
}

PointStyle PlotWindow::styleOf(size_t i) const
{
    const auto& h = points_[i];
    if (h.style != PointStyle::Auto) return h.style;
    if (h.draggable) return PointStyle::Handle;
    for (size_t j = 0; j < i; ++j)
        if (!points_[j].draggable && points_[j].style == PointStyle::Auto) return PointStyle::Hollow;
    return PointStyle::Support;
}

bool PlotWindow::pointsChanged()
{
    bool c = changed_;
    changed_ = false;
    return c;
}

void PlotWindow::setCurve(int index, const std::vector<double>& X, const std::vector<double>& Y,
                          float width)
{
    if (X.size() != Y.size())
        throw std::invalid_argument("PlotWindow::setCurve: X and Y sizes differ");
    if (index < 0) throw std::invalid_argument("PlotWindow::setCurve: negative index");
    if ((size_t)index >= curves_.size()) curves_.resize(index + 1);
    curves_[index].X = X;
    curves_[index].Y = Y;
    curves_[index].width = width;
}

void PlotWindow::clearCurves() { curves_.clear(); }

void PlotWindow::setCurveColor(int index, unsigned char r, unsigned char g, unsigned char b)
{
    if (index < 0) throw std::invalid_argument("PlotWindow::setCurveColor: negative index");
    if ((size_t)index >= curves_.size()) curves_.resize(index + 1);
    Curve& c = curves_[index];
    c.colored = true;
    c.r = r; c.g = g; c.b = b;
}

void PlotWindow::setLabel(int index, const std::string& text)
{
    if (index < 0) throw std::invalid_argument("PlotWindow::setLabel: negative index");
    if ((size_t)index >= curves_.size()) curves_.resize(index + 1);
    curves_[index].label = text;
}

PlotWindow::Viewport PlotWindow::viewport() const
{
    int w = 0, h = 0;
    SDL_GetRenderOutputSize(renderer_, &w, &h);
    return {kMarginLeft, kMarginTop,
            w - kMarginLeft - kMarginRight, h - kMarginTop - kMarginBottom,
            xmin_, xmax_, ymin_, ymax_};
}

int PlotWindow::hitTest(const Viewport& vp, float px, float py) const
{
    int best = -1;
    float bestD2 = kHitRadius * kHitRadius;
    for (size_t i = 0; i < points_.size(); ++i) {
        if (!points_[i].draggable) continue;
        float dx = vp.sx(points_[i].p.x) - px;
        float dy = vp.sy(points_[i].p.y) - py;
        float d2 = dx * dx + dy * dy;
        if (d2 <= bestD2) { bestD2 = d2; best = (int)i; }
    }
    return best;
}

// ---------------------------------------------------------------------------
// События
// ---------------------------------------------------------------------------
bool PlotWindow::processEvents()
{
    Uint64 now = SDL_GetTicksNS();
    dt_ = lastTicksNS_ ? (now - lastTicksNS_) * 1e-9 : 0.0;
    lastTicksNS_ = now;

    keys_.clear();

    const Viewport vp = viewport();
    SDL_Event e;
    while (SDL_PollEvent(&e)) {
        // координаты мыши -> координаты рендера (важно при масштабировании экрана в Windows)
        SDL_ConvertEventToRenderCoordinates(renderer_, &e);

        switch (e.type) {
        case SDL_EVENT_QUIT:
        case SDL_EVENT_WINDOW_CLOSE_REQUESTED:
            return false;

        case SDL_EVENT_KEY_DOWN:
            if (e.key.key == SDLK_ESCAPE || e.key.key == SDLK_Q) return false;
            // по положению клавиши, чтобы не зависеть от раскладки
            if (e.key.scancode >= SDL_SCANCODE_A && e.key.scancode <= SDL_SCANCODE_Z && !e.key.repeat)
                keys_ += (char)('A' + (e.key.scancode - SDL_SCANCODE_A));
            if (e.key.key == SDLK_SPACE && !e.key.repeat) {
                if (autoPoint_ >= 0) {
                    autoPoint_ = -1;
                } else {
                    int id = lastDragged_;
                    for (size_t i = 0; id < 0 && i < points_.size(); ++i)
                        if (points_[i].draggable) id = (int)i;
                    if (id >= 0) {
                        autoPoint_ = id;
                        autoOrigin_ = points_[id].p;
                        autoStartNS_ = now;
                        dragged_ = -1;
                    }
                }
            }
            if (autoPoint_ < 0) {
                if (e.key.key == SDLK_UP)    autoAmp_ += 0.05;
                if (e.key.key == SDLK_DOWN)  autoAmp_ = std::max(0.05, autoAmp_ - 0.05);
                if (e.key.key == SDLK_RIGHT) autoK_ += 0.5;
                if (e.key.key == SDLK_LEFT)  autoK_ = std::max(0.5, autoK_ - 0.5);
            }
            break;

        case SDL_EVENT_MOUSE_BUTTON_DOWN:
            if (e.button.button == SDL_BUTTON_LEFT && vp.valid()) {
                dragged_ = hitTest(vp, e.button.x, e.button.y);
                if (dragged_ >= 0) lastDragged_ = dragged_;
                if (dragged_ >= 0 && dragged_ == autoPoint_) autoPoint_ = -1;
            }
            break;

        case SDL_EVENT_MOUSE_BUTTON_UP:
            if (e.button.button == SDL_BUTTON_LEFT) dragged_ = -1;
            break;

        case SDL_EVENT_MOUSE_MOTION:
            if (!vp.valid()) break;
            if (dragged_ >= 0) {
                // не даём утащить точку за пределы осей
                double x = std::clamp(vp.wx(e.motion.x), xmin_, xmax_);
                double y = std::clamp(vp.wy(e.motion.y), ymin_, ymax_);
                points_[dragged_].p = {x, y};
                changed_ = true;
            } else {
                int h = hitTest(vp, e.motion.x, e.motion.y);
                if (h != hovered_) {
                    hovered_ = h;
                    SDL_SetCursor(h >= 0 ? cursorHand_ : cursorDefault_);
                }
            }
            break;
        }
    }

    if (autoPoint_ >= 0) {
        double t = (now - autoStartNS_) * 1e-9;
        double x = autoOrigin_.x + autoAmp_ * (std::cos(autoK_ * t) - 1);
        points_[autoPoint_].p = {std::clamp(x, xmin_, xmax_), autoOrigin_.y};
        changed_ = true;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Отрисовка
// ---------------------------------------------------------------------------
void PlotWindow::render()
{
    SDL_SetRenderDrawColor(renderer_, 255, 255, 255, 255);
    SDL_RenderClear(renderer_);

    const Viewport vp = viewport();
    if (vp.valid()) {
        drawGrid(vp);

        SDL_Rect clip{(int)vp.left, (int)vp.top, (int)vp.w + 1, (int)vp.h + 1};
        SDL_SetRenderClipRect(renderer_, &clip);
        drawSupports(vp);
        drawCurves(vp);
        SDL_SetRenderClipRect(renderer_, nullptr);

        drawPoints(vp);
        drawLabels(vp);
        drawHelp(vp);
    }

    SDL_SetRenderDrawColor(renderer_, kInk.r, kInk.g, kInk.b, 255);
    SDL_RenderDebugText(renderer_, kMarginLeft, 10, title_.c_str());

    if (autoPoint_ >= 0 && vp.valid()) {
        char buf[96];
        std::snprintf(buf, sizeof buf, "x = %.2f + %.2f (cos %.2f t - 1),  y = %.2f",
                      autoOrigin_.x, autoAmp_, autoK_, autoOrigin_.y);
        SDL_SetRenderDrawColor(renderer_, kText.r, kText.g, kText.b, 255);
        SDL_RenderDebugText(renderer_, vp.left + vp.w - 8.0f * SDL_strlen(buf), 10, buf);
    }

    SDL_RenderPresent(renderer_);  // с vsync ждёт следующего кадра
}

void PlotWindow::drawGrid(const Viewport& vp)
{
    char buf[64];
    const float left = vp.left, top = vp.top, pw = vp.w, ph = vp.h;
    double xs = niceStep(xmax_ - xmin_, std::max(2, (int)(pw / 100)));
    double ys = niceStep(ymax_ - ymin_, std::max(2, (int)(ph / 60)));

    for (double gx = std::ceil(xmin_ / xs) * xs; gx <= xmax_ + xs * 1e-9; gx += xs) {
        float px = vp.sx(gx);
        SDL_SetRenderDrawColor(renderer_, kGrid.r, kGrid.g, kGrid.b, 255);
        SDL_RenderLine(renderer_, px, top, px, top + ph);
        formatTick(buf, sizeof buf, gx, xs);
        SDL_SetRenderDrawColor(renderer_, kText.r, kText.g, kText.b, 255);
        SDL_RenderDebugText(renderer_, px - 4.0f * SDL_strlen(buf), top + ph + 8, buf);
    }
    for (double gy = std::ceil(ymin_ / ys) * ys; gy <= ymax_ + ys * 1e-9; gy += ys) {
        float py = vp.sy(gy);
        SDL_SetRenderDrawColor(renderer_, kGrid.r, kGrid.g, kGrid.b, 255);
        SDL_RenderLine(renderer_, left, py, left + pw, py);
        formatTick(buf, sizeof buf, gy, ys);
        SDL_SetRenderDrawColor(renderer_, kText.r, kText.g, kText.b, 255);
        SDL_RenderDebugText(renderer_, left - 8 - 8.0f * SDL_strlen(buf), py - 4, buf);
    }

    // оси x=0, y=0
    SDL_SetRenderDrawColor(renderer_, kAxis.r, kAxis.g, kAxis.b, 255);
    if (ymin_ < 0 && ymax_ > 0) SDL_RenderLine(renderer_, left, vp.sy(0), left + pw, vp.sy(0));
    if (xmin_ < 0 && xmax_ > 0) SDL_RenderLine(renderer_, vp.sx(0), top, vp.sx(0), top + ph);

    // рамка
    SDL_SetRenderDrawColor(renderer_, kFrame.r, kFrame.g, kFrame.b, 255);
    SDL_FRect frame{left, top, pw, ph};
    SDL_RenderRect(renderer_, &frame);
}

void PlotWindow::drawCurves(const Viewport& vp)
{
    for (size_t k = 0; k < curves_.size(); ++k) {
        const auto& X = curves_[k].X;
        const auto& Y = curves_[k].Y;
        const Color c = curves_[k].colored ? Color{curves_[k].r, curves_[k].g, curves_[k].b}
                                           : kPalette[k % std::size(kPalette)];
        const float width = curves_[k].width;
        SDL_SetRenderDrawColor(renderer_, c.r, c.g, c.b, 255);

        std::vector<SDL_FPoint> pts(X.size());

        // рисуем кусками между NaN/inf, чтобы разрывы не соединялись линией
        size_t start = 0;
        while (start < X.size()) {
            size_t n = 0, i = start;
            for (; i < X.size() && std::isfinite(X[i]) && std::isfinite(Y[i]); ++i)
                pts[n++] = {vp.sx(X[i]), vp.sy(Y[i])};
            if (n >= 2) {
                drawThickPolyline(renderer_, pts.data(), (int)n, width, c);
            } else if (n == 1) {
                fillCircle(renderer_, pts[0].x, pts[0].y, std::max(width / 2, 1.f), c);
            }
            start = i + 1;
        }
    }
}

void PlotWindow::drawLabels(const Viewport& vp)
{
    constexpr float scale = 2;
    float y = vp.top + 12;
    SDL_SetRenderScale(renderer_, scale, scale);
    for (size_t k = 0; k < curves_.size(); ++k) {
        if (curves_[k].label.empty()) continue;
        const Color c = curves_[k].colored ? Color{curves_[k].r, curves_[k].g, curves_[k].b}
                                           : kPalette[k % std::size(kPalette)];
        SDL_SetRenderDrawColor(renderer_, c.r, c.g, c.b, 255);
        SDL_RenderDebugText(renderer_, (vp.left + 12) / scale, y / scale, curves_[k].label.c_str());
        y += 24;
    }
    SDL_SetRenderScale(renderer_, 1, 1);
}

void PlotWindow::drawHelp(const Viewport& vp)
{
    constexpr float scale = 2;
    size_t width = 0;
    for (const auto& line : help_) width = std::max(width, line.size());
    const float x = vp.left + vp.w - 12 - 8 * scale * width;
    float y = vp.top + 12;
    SDL_SetRenderScale(renderer_, scale, scale);
    SDL_SetRenderDrawColor(renderer_, kText.r, kText.g, kText.b, 255);
    for (const auto& line : help_) {
        SDL_RenderDebugText(renderer_, x / scale, y / scale, line.c_str());
        y += 22;
    }
    SDL_SetRenderScale(renderer_, 1, 1);
}

void PlotWindow::drawPoints(const Viewport& vp)
{
    char buf[64];
    for (size_t i = 0; i < points_.size(); ++i) {
        const auto& h = points_[i];
        float px = vp.sx(h.p.x), py = vp.sy(h.p.y);
        bool active = ((int)i == dragged_ || (int)i == hovered_);

        switch (styleOf(i)) {
        case PointStyle::Handle:
            fillCircle(renderer_, px, py, kPointRadius + (active ? 3.f : 1.5f), kInk);
            fillCircle(renderer_, px, py, kPointRadius + (active ? 1.5f : 0.f), kRed);
            break;
        case PointStyle::Hollow:
            fillCircle(renderer_, px, py, kPointRadius, kInk);
            fillCircle(renderer_, px, py, kPointRadius - 2, kWhite);
            break;
        case PointStyle::Pin:
            fillCircle(renderer_, px, py, 4.5f, kInk);
            break;
        default:
            break;
        }

        if (active) {  // подпись с координатами
            std::snprintf(buf, sizeof buf, "(%.3g, %.3g)", h.p.x, h.p.y);
            SDL_SetRenderDrawColor(renderer_, kInk.r, kInk.g, kInk.b, 255);
            SDL_RenderDebugText(renderer_, px + 12, py - 16, buf);
        }
    }
}

void PlotWindow::drawSupports(const Viewport& vp)
{
    for (size_t i = 0; i < points_.size(); ++i) {
        if (styleOf(i) != PointStyle::Support) continue;
        float px = vp.sx(points_[i].p.x), py = vp.sy(points_[i].p.y);
        float x0 = px - kSupportWidth / 2;
        SDL_FPoint base[2] = {{x0, py}, {x0 + kSupportWidth, py}};
        drawThickPolyline(renderer_, base, 2, 2.5f, kInk);
        float step = kSupportWidth / kHatchCount;
        for (int k = 0; k < kHatchCount; ++k) {
            float x = x0 + k * step;
            SDL_FPoint hatch[2] = {{x, py}, {x + kHatch, py - kHatch}};
            drawThickPolyline(renderer_, hatch, 2, 2.0f, kInk);
        }
    }
}
