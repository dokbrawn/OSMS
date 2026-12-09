#include <iostream>
#include <vector>
#include <string>
#include <iomanip>

using namespace std;

vector<int> toBits(int v)
{
    vector<int> b(5);
    for (int i = 0; i < 5; i++)
        b[i] = (v >> (4 - i)) & 1;
    return b;
}

vector<int> gold(vector<int> x, vector<int> y, int n, bool corrected)
{
    vector<int> out;
    for (int i = 0; i < n; i++)
    {
        out.push_back(x[4] ^ y[4]);
        int fx = corrected ? (x[0] ^ x[2] ^ x[3] ^ x[4]) : (x[3] ^ x[4]);
        int fy = y[1] ^ y[4];
        for (int k = 4; k > 0; k--)
        {
            x[k] = x[k - 1];
            y[k] = y[k - 1];
        }
        x[0] = fx;
        y[0] = fy;
    }
    return out;
}

int corr(const vector<int>& a, const vector<int>& b)
{
    int s = 0;
    for (size_t i = 0; i < a.size(); i++)
        s += (2 * a[i] - 1) * (2 * b[i] - 1);
    return s;
}

vector<int> cshift(const vector<int>& a, int k)
{
    int n = a.size();
    vector<int> r(n);
    for (int i = 0; i < n; i++)
        r[(i + k) % n] = a[i];
    return r;
}

string str(const vector<int>& a)
{
    string s;
    for (size_t i = 0; i < a.size(); i++)
        s += char('0' + a[i]);
    return s;
}

int main(int argc, char** argv)
{
    if (argc > 2 || (argc == 2 && string(argv[1]) != "--corrected")) {
        cerr << "Usage: gold [--corrected]" << endl;
        return 2;
    }
    const bool corrected = argc == 2;
    cout << "Mode: " << (corrected ? "corrected Gold pair" : "Fig. 4.5") << endl;
    const int num = 1;
    const int N = 31;

    vector<int> x = toBits(num);
    vector<int> y = toBits(num + 7);

    vector<int> g1 = gold(x, y, N, corrected);

    cout << "x = " << str(x) << ", y = " << str(y) << endl;
    cout << "Gold sequence 1: " << str(g1) << endl << endl;

    cout << "Shift | Sequence" << string(N - 8, ' ') << " | Autocorrelation" << endl;
    for (int k = 0; k < N; k++)
    {
        vector<int> sh = cshift(g1, k);
        int c = corr(g1, sh);
        cout << setw(5) << k << " | " << str(sh) << " | "
             << c << "/" << N << " = " << fixed << setprecision(4) << (double)c / N << endl;
    }

    vector<int> x2 = toBits(num + 1);
    vector<int> y2 = toBits(num + 7 - 5);
    vector<int> g2 = gold(x2, y2, N, corrected);

    cout << endl;
    cout << "x = " << str(x2) << ", y = " << str(y2) << endl;
    cout << "Gold sequence 2: " << str(g2) << endl << endl;

    int cc = corr(g1, g2);
    cout << "Cross-correlation: " << cc << "/" << N << " = "
         << fixed << setprecision(4) << (double)cc / N << endl;

    return 0;
}
