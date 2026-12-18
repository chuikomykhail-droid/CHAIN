#pragma once
#include <string>
#include <vector>

struct SDL_Window;
struct SDL_Renderer;
struct SDL_Cursor;

struct Point { double x = 0, y = 0; };

enum class PointStyle { Auto, Support, Pin, Hollow, Handle };

// Неблокирующее окно с графиком. Цикл кадров крутится снаружи (в main):
//
//     PlotWindow win("title", xmin, xmax, ymin, ymax);
//     int B = win.addPoint({1, 1}, true);        // точка, которую можно таскать
//     while (win.processEvents()) {
//         if (win.pointsChanged()) {
//             Point b = win.point(B);
//             ... посчитать X, Y ...
//             win.setCurve(0, X, Y);
//         }
//         win.render();                         // ~60 кадров/с (vsync)
//     }
//
// Окно ничего не считает: только хранит точки и кривые и рисует их.
// Диапазон осей фиксирован (setRange), чтобы точка не "убегала" из-под мыши.
class PlotWindow {
public:
    PlotWindow(const std::string& title,
               double xmin, double xmax, double ymin, double ymax,
               int width = 1000, int height = 600);
    ~PlotWindow();
    PlotWindow(const PlotWindow&) = delete;
    PlotWindow& operator=(const PlotWindow&) = delete;

    // Обработать события (мышь, клавиатура). false — окно закрыли (крестик / Esc / Q).
    bool processEvents();
    // Время в секундах между двумя последними вызовами processEvents() (длительность кадра).
    // При vsync обычно ~1/60 с. На первом кадре — 0.
    double dt() const { return dt_; }
    // Нарисовать кадр. Ждёт vsync, поэтому задаёт частоту цикла.
    void render();

    void setRange(double xmin, double xmax, double ymin, double ymax);

    // Точки. Возвращает id точки (0, 1, 2, ...).
    int   addPoint(Point p, bool draggable = false);
    Point point(int id) const;
    void  setPoint(int id, Point p);
    void  setPointStyle(int id, PointStyle style);
    void  setAutoMotion(double amplitude, double k);
    bool  autoMotionActive() const { return autoPoint_ >= 0; }
    double autoAmplitude() const { return autoAmp_; }
    double autoFrequency() const { return autoK_; }
    // true, если какую-то точку сдвинули с прошлого вызова (первый вызов — всегда true).
    bool  pointsChanged();

    // Кривые. index — номер кривой (0, 1, ...), цвет зависит от номера.
    // width — толщина линии в пикселях.
    void setCurve(int index, const std::vector<double>& X, const std::vector<double>& Y,
                  float width = 2.0f);
    void clearCurves();
    void setCurveColor(int index, unsigned char r, unsigned char g, unsigned char b);
    // Подпись в левом верхнем углу, цветом кривой index (только ASCII).
    void setLabel(int index, const std::string& text);
    // Подсказка в правом верхнем углу, по строке на элемент (только ASCII).
    void setHelp(const std::vector<std::string>& lines) { help_ = lines; }

    // true, если клавишу-букву ('A'..'Z') нажали с прошлого processEvents().
    bool keyPressed(char key) const { return keys_.find(key) != std::string::npos; }

private:
    struct Viewport;
    struct Curve  {
        std::vector<double> X, Y;
        float width = 2.0f;
        bool colored = false;
        unsigned char r = 0, g = 0, b = 0;
        std::string label;
    };
    struct Handle { Point p; bool draggable; PointStyle style = PointStyle::Auto; };

    Viewport viewport() const;
    int  hitTest(const Viewport& vp, float px, float py) const;
    void drawGrid(const Viewport& vp);
    void drawCurves(const Viewport& vp);
    void drawLabels(const Viewport& vp);
    void drawHelp(const Viewport& vp);
    void drawPoints(const Viewport& vp);
    void drawSupports(const Viewport& vp);
    PointStyle styleOf(size_t i) const;

    SDL_Window*   window_   = nullptr;
    SDL_Renderer* renderer_ = nullptr;
    SDL_Cursor*   cursorHand_    = nullptr;
    SDL_Cursor*   cursorDefault_ = nullptr;

    std::string title_;
    double xmin_, xmax_, ymin_, ymax_;

    std::vector<Curve>  curves_;
    std::vector<Handle> points_;
    int  dragged_ = -1;   // id точки, которую сейчас тащат
    int  hovered_ = -1;   // id точки под курсором
    bool changed_ = true;
    std::vector<std::string> help_;
    std::string keys_;    // буквы, нажатые за последний processEvents()

    unsigned long long lastTicksNS_ = 0;   // время прошлого processEvents(), нс
    double dt_ = 0;

    int    autoPoint_ = -1;
    int    lastDragged_ = -1;
    double autoAmp_ = 0.3;
    double autoK_ = 6.283185307179586;
    Point  autoOrigin_;
    unsigned long long autoStartNS_ = 0;
};
