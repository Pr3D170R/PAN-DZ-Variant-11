// Вариант 11. Расчёт двух траекторий на общей сетке скорости и высоты.
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cmath>
#include <vector>
#include <string>
using namespace std;

const double RAD = 3.141592653589793 / 180.0;

// Во всех файлах ГОСТ один формат: высота в метрах и значение величины.
class Table {
    vector<double> height, value;
public:
    bool load(string name) {
        ifstream file(name);
        if (!file) return false;
        double h, y;
        while (file >> ws && !file.eof()) {
            if (!(file >> h >> y) || y <= 0) return false;
            if (!height.empty() && h <= height.back()) return false;
            height.push_back(h);
            value.push_back(y);
        }
        return file.eof() && height.size() >= 2 &&
               height.front() == 0 && height.back() >= 8000;
    }

    // Между соседними строками считаем изменение величины линейным.
    double get(double h) const {
        if (h < height.front() || h > height.back()) return -1;
        for (size_t i = 1; i < height.size(); i++) {
            if (h <= height[i]) {
                double part = (h - height[i-1]) / (height[i] - height[i-1]);
                return value[i-1] + part * (value[i] - value[i-1]);
            }
        }
        return -1;
    }
};

class Environment {
    Table temperature, pressure, density, gravity, sound;
public:
    bool load() {
        return temperature.load("gost/temperature.txt") &&
               pressure.load("gost/pressure.txt") &&
               density.load("gost/density.txt") &&
               gravity.load("gost/gravity.txt") &&
               sound.load("gost/sound.txt");
    }
    double getDensity(double h) const { return density.get(h); } // Возвращает плотность воздуха на заданной высоте.
    double getGravity(double h) const { return gravity.get(h); } // Возвращает ускорение свободного падения.
    double getSound(double h) const { return sound.get(h); } // Возвращает скорость звука на заданной высоте.
    double getTemperature(double h) const { return temperature.get(h); } // Возвращает температуру воздуха в кельвинах.
    double getPressure(double h) const { return pressure.get(h); } // Возвращает атмосферное давление в паскалях.
};

// Исходные условия манёвра и число интервалов. Скорости внутри программы в м/с.
class Task {
public:
    double h0 = 500, h1 = 8000, v0 = 330 / 3.6, v1 = 900 / 3.6;
    int rows = 30, cols = 19, parts = 8;
    double H(int i) const { return h0 + (h1-h0)*i/rows; } // Преобразует индекс строки сетки в физическую высоту.
    double V(int j) const { return v0 + (v1-v0)*j/cols; } // Преобразует индекс столбца сетки в физическую скорость.
};

// Данные одного перехода. allowed=false означает, что идти так нельзя.
struct Edge {
    bool allowed = false;
    double time = 0, fuel = 0, distance = 0;
    double alpha = 0, theta = 0, thrust = 0;
};

class Engine {
    int count = 3;                 // НК-8-2, по варианту
    double limit = 1.10;           // 110 процентов
    double nominal = 105000;       // Н на двигатель, приближение старой программы
    double cp = 0.329;             // кг/(кгс ч), оценка, см. пояснение
public:
    double thrust(double rho, double rho0) const {
        return count * nominal * limit * rho / rho0;
    }
    double consumeFuel(double P, double dt) const {
        // 9.80665 Н в одном кгс, 3600 секунд в часе.
        return P * cp * dt / (9.80665 * 3600);
    }
};

struct Balance {
    double error, rate, sinTheta;
};

class Aircraft {
    Engine engine;
    double mass = 98000, area = 201;  // Ту-154, кг и м²
    // Учебная аэродинамика из исходного кода. Угол установки тяги принят нулевым.
    double cx0 = 0.02, k = 0.05, slope = 5, cyMax = 1.2, alphaMax = 0.2;

    // Проверяем пробный угол атаки сразу по двум уравнениям движения.
    Balance balance(double alpha, double Q, double P, double weight,
                    double V, double dh, double dv) const {
        double cy = slope * alpha;
        double lift = Q * cy;
        double drag = Q * (cx0 + k * cy * cy);
        Balance b;
        // rate показывает, какая доля всего ребра проходится за секунду.
        b.rate = (P*cos(alpha) - drag) / (mass*dv + weight*dh/V);
        b.sinTheta = dh*b.rate/V;
        double square = 1 - b.sinTheta*b.sinTheta;
        if (square < 0) square = 0; // недопустимый корень отсекаем ниже
        b.error = lift + P*sin(alpha) - weight*sqrt(square);
        return b;
    }
public:
    double getMass() const { return mass; }

    Edge segment(const Environment& air, double h, double v,
                 double dh, double dv, int parts) const {
        Edge e;
        // Каждую часть считаем по условиям в её середине.
        for (int s = 0; s < parts; s++) {
            double u = (s + 0.5) / parts;
            double H = h + u*dh, V = v + u*dv;
            double rho = air.getDensity(H);
            double Q = 0.5 * rho * V * V * area;
            double W = mass * air.getGravity(H);
            double P = engine.thrust(rho, air.getDensity(0));

            // Ищем угол, при котором нормальные силы уравновешены.
            double right = alphaMax;
            if (slope*right > cyMax) right = cyMax/slope;
            double left = -right;
            if (balance(left,Q,P,W,V,dh,dv).error > 0 ||
                balance(right,Q,P,W,V,dh,dv).error < 0) return e;
            for (int step = 0; step < 45; step++) {
                double mid = (left + right) / 2;
                if (balance(mid,Q,P,W,V,dh,dv).error < 0) left = mid;
                else right = mid;
            }
            double alpha = (left + right) / 2;
            Balance b = balance(alpha,Q,P,W,V,dh,dv);
            if (b.rate <= 0 || b.sinTheta < 0 || b.sinTheta >= 1 ||
                fabs(b.error) > 0.0000001*W) return e;

            double theta = asin(b.sinTheta);
            double dt = 1 / (parts*b.rate);
            e.time += dt;
            e.distance += V*cos(theta)*dt;
            e.fuel += engine.consumeFuel(P,dt);
            e.alpha += alpha*dt;
            e.theta += theta*dt;
            e.thrust += P*dt;
        }
        // В итоговую строку записываем средние за время участка значения.
        e.alpha /= e.time;
        e.theta /= e.time;
        e.thrust /= e.time;
        e.allowed = true;
        return e;
    }
};

struct TrajectoryPoint {
    int i, j;
    char mode;
    Edge edge;
};

// Ширина каждого поля CSV, включая пробелы перед значением.
const int WIDTH = 12;

class Trajectory {
public:
    vector<TrajectoryPoint> points;
    double time = 0, fuel = 0, distance = 0;
    void addPoint(int i, int j, char mode, const Edge& e) {
        TrajectoryPoint point = {i,j,mode,e};
        points.push_back(point);
        time += e.time;
        fuel += e.fuel;
        distance += e.distance;
    }

    bool save(string name, const Task& task, const Aircraft& plane,
              const Environment& air, ofstream& summary) const {
        ofstream f(name + ".csv");
        if (!f) return false;
        // setw действует только на следующее поле, поэтому повторяем его в цикле.
        string titles[] = {"step","mode","H_m","V_kmh","t_s","L_m","alpha_deg",
            "theta_deg","m_kg","G_kg","P_N","M","dt_s","dG_kg","T_K","p_Pa",
            "rho_kg_m3","g_ms2","a_ms"};
        for (int k = 0; k < 19; k++) {
            if (k > 0) f << ',';
            f << setw(WIDTH) << titles[k];
        }
        f << '\n' << fixed;
        double t = 0, G = 0, L = 0;
        for (size_t n = 0; n < points.size(); n++) {
            const TrajectoryPoint& p = points[n];
            const Edge& e = p.edge;
            double H = task.H(p.i), V = task.V(p.j);
            t += e.time;
            G += e.fuel;
            L += e.distance;
            f << setw(WIDTH) << n << ',' << setw(WIDTH) << p.mode;
            double data[] = {H, V*3.6, t, L, e.alpha/RAD, e.theta/RAD,
                plane.getMass()-G, G, e.thrust, V/air.getSound(H), e.time, e.fuel,
                air.getTemperature(H), air.getPressure(H), air.getDensity(H),
                air.getGravity(H), air.getSound(H)};
            for (int k = 0; k < 17; k++) {
                f << ',';
                // Для числа Маха, плотности и g сохраняем больше знаков.
                if (k == 9 || k == 14 || k == 15) f << setprecision(6);
                else f << setprecision(3);
                if (n == 0 && (k == 4 || k == 5)) f << setw(WIDTH) << "";
                else f << setw(WIDTH) << data[k];
            }
            f << '\n';
        }
        f.close();
        summary << setw(WIDTH) << name << ',' << setw(WIDTH) << time << ','
                << setw(WIDTH) << fuel << ',' << setw(WIDTH) << distance << ','
                << setw(WIDTH) << plane.getMass()-fuel << '\n';
        cout << name << "   T = " << time << " s   G = " << fuel << " kg\n";
        return !f.fail() && !summary.fail();
    }
};

// У каждого узла не более трёх выходов.
struct Node {
    Edge edge[3];
    double best = -1;  // цена пути до цели. Минус один означает отсутствие пути
    int choice = -1;
};

class DynamicProgrammingSolver {
    int rows, cols;
    vector<vector<Node>> grid;
    // A — разгон, B — набор высоты, C — оба изменения одновременно.
    int up[3] = {0,1,1};
    int right[3] = {1,0,1};

    void init(int h, int v) {
        rows = h;
        cols = v;
        grid.resize(rows+1);
        for (int i = 0; i <= rows; i++) grid[i].resize(cols+1);
    }
public:
    void build(const Task& task, const Aircraft& plane, const Environment& air) {
        init(task.rows,task.cols);
        for (int i = 0; i <= rows; i++) {
            for (int j = 0; j <= cols; j++) {
                for (int d = 0; d < 3; d++) {
                    int r = i+up[d], c = j+right[d];
                    if (r > rows || c > cols) continue;
                    double dh = task.H(r)-task.H(i);
                    double dv = task.V(c)-task.V(j);
                    grid[i][j].edge[d] = plane.segment(air,task.H(i),task.V(j),dh,dv,task.parts);
                }
            }
        }
    }


    bool solve(bool minFuel, Trajectory& path) {
        // Идём от финиша к старту. Соседи справа и сверху уже посчитаны.
        for (int i = rows; i >= 0; i--) {
            for (int j = cols; j >= 0; j--) {
                Node& node = grid[i][j];
                node.best = -1;
                node.choice = -1;
                if (i == rows && j == cols) {
                    node.best = 0;
                    continue;
                }
                for (int d = 0; d < 3; d++) {
                    const Edge& e = node.edge[d];
                    if (!e.allowed) continue;
                    double rest = grid[i+up[d]][j+right[d]].best;
                    if (rest < 0) continue;
                    double cost = e.time;
                    if (minFuel) cost = e.fuel;
                    // Беллман: затраты на этот шаг плюс лучший остаток пути.
                    if (node.best < 0 || cost+rest < node.best) {
                        node.best = cost+rest;
                        node.choice = d;
                    }
                }
            }
        }
        if (grid[0][0].best < 0) return false;

        // Теперь следуем сохранённым решениям от старта к финишу.
        int i = 0, j = 0;
        path = Trajectory();
        path.points.reserve(rows + cols + 1);
        path.addPoint(0,0,'S',Edge());
        while (i != rows || j != cols) {
            int d = grid[i][j].choice;
            if (d < 0) return false;
            const Edge& e = grid[i][j].edge[d];
            i += up[d];
            j += right[d];
            path.addPoint(i,j,"ABC"[d],e);
        }
        double sum = path.time;
        if (minFuel) sum = path.fuel;
        return fabs(sum-grid[0][0].best) < 1e-9*(1+sum);
    }

};

int main() {
    DynamicProgrammingSolver solver;
    Trajectory fast, economical;
    Task task;
    Aircraft plane;
    Environment air;
    if (!air.load()) {
        cerr << "Check the five tables in gost/ and the working directory.\n";
        return 1;
    }
    if (task.rows <= 0 || task.cols <= 0 || task.parts <= 0 ||
        task.h0 < 0 || task.h1 > 8000 || task.h0 >= task.h1 ||
        task.v0 <= 0 || task.v0 >= task.v1) {
        cerr << "Invalid task parameters\n";
        return 1;
    }
    solver.build(task,plane,air);
    if (!solver.solve(false,fast) || !solver.solve(true,economical)) {
        cerr << "No feasible path or inconsistent cost\n";
        return 1;
    }
    if (fast.time > economical.time+1e-8 || economical.fuel > fast.fuel+1e-8 ||
        fast.fuel >= plane.getMass() || economical.fuel >= plane.getMass()) {
        cerr << "Check totals\n";
        return 1;
    }
    cout << fixed << setprecision(3) << "Tu-154 / Variant 11.\n";
    ofstream summary("summary.csv");
    summary << fixed << setprecision(3)
            << setw(WIDTH) << "criterion" << ',' << setw(WIDTH) << "T_s" << ','
            << setw(WIDTH) << "G_kg" << ',' << setw(WIDTH) << "L_m" << ','
            << setw(WIDTH) << "m_final_kg" << '\n';
    if (!fast.save("time",task,plane,air,summary) ||
        !economical.save("fuel",task,plane,air,summary)) {
        cerr << "Cannot write CSV files\n";
        return 1;
    }
    summary.close();
    if (summary.fail()) return 1;
    return 0;
}
