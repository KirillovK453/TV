#include <fstream>
#include <iostream>
#include <cmath>
#include <cstdlib>
#include <ctime>
#include <vector>
#include <algorithm>
#include <iomanip>

using namespace std;

// 12** Theoretical distribution function
double F(double x, double sigma)
{
    if (x < 0) return 0;
    return 1.0 - exp(-(x * x) / (2.0 * sigma * sigma));
}

// 13** Empirical distribution function
double Fn(double value, const vector<double>& x, int n)
{
    int count = 0;
    for (int i = 0; i < n; i++)
    {
        if (x[i] < value) count++;
        else break;
    }
    return (double)count / n;
}

// 15** Theoretical probability density
double f(double x, double sigma)
{
    if (x < 0) return 0;
    return (x / (sigma * sigma)) *
        exp(-(x * x) / (2.0 * sigma * sigma));
}
// 24** Gamma function
double gammaValue(double a)
{
    const double PI = 3.141592653589793;

    if (a == 1.0)
        return 1.0;

    if (a == 0.5)
        return sqrt(PI);

    return (a - 1.0) * gammaValue(a - 1.0);
}
double chiDensity(double x, int df)
{
    if (x <= 0.0)
        return 0.0;

    double a = df / 2.0;

    return pow(x, a - 1.0) * exp(-x / 2.0)
        / (pow(2.0, a) * gammaValue(a));
}
// 24** Chi-square distribution
double chiDistribution(double x, int df)
{
    if (x <= 0.0)
        return 0.0;

    const int N = 10000;
    double h = sqrt(x) / N;
    double sum = 0.0;

    for (int i = 0; i <= N; i++)
    {
        double u = i * h;
        double value;

        if (i == 0 && df == 1)
            value = sqrt(2.0 / 3.141592653589793);
        else
            value = 2.0 * u * chiDensity(u * u, df);

        if (i == 0 || i == N)
            sum += value / 2.0;
        else
            sum += value;
    }

    return h * sum;
}
// 24** Critical value
double criticalValue(double alpha, int df)
{
    double target = 1.0 - alpha;
    double low = 0.0;
    double high = df;

    while (chiDistribution(high, df) < target)
    {
        high *= 2.0;

        if (high > 1024.0 * df)
            return -1.0;
    }

    for (int i = 0; i < 40; i++)
    {
        double mid = (low + high) / 2.0;

        if (chiDistribution(mid, df) < target)
            low = mid;
        else
            high = mid;
    }

    return (low + high) / 2.0;
}
int main()
{
    srand((unsigned int)time(0));

    double sigma;
    int n;

    cout << "Variant 8. Molecular collision speed" << endl;
    cout << "Rayleigh distribution with parameter sigma" << endl;
    cout << "Enter sigma: ";
    cin >> sigma;
    cout << "Enter n: ";
    cin >> n;

    if (!cin || sigma <= 0 || n <= 0)
    {
        cout << "Error!" << endl;
        return 1;
    }

    vector<double> x(n);
    for (int i = 0; i < n; i++)
    {
        // 1** Uniform number
        double u = (rand() + 1.0) / (RAND_MAX + 2.0);

        // 2** Rayleigh distribution
        x[i] = sigma * sqrt(-2.0 * log(1.0 - u));
    }

    // 3** Sorted sample
    sort(x.begin(), x.end());
    cout << "\nSorted sample:" << endl;
    for (int i = 0; i < n; i++)
    {
        cout << "X[" << i + 1 << "] = " << x[i] << endl;
    }

    const double PI = 3.141592653589793;

    // 4** Expectation
    double M = sigma * sqrt(PI / 2.0);

    // 5** Sample mean
    double sum = 0;
    for (int i = 0; i < n; i++)
    {
        sum += x[i];
    }
    double mean = sum / n;

    // 6** Mean deviation
    double deltaM = fabs(M - mean);

    // 7** Variance
    double D = (4.0 - PI) / 2.0 * sigma * sigma;

    // 8** Sample variance
    double sum2 = 0;
    for (int i = 0; i < n; i++)
    {
        sum2 += (x[i] - mean) * (x[i] - mean);
    }
    double S2 = sum2 / n;

    // 9** Variance deviation
    double deltaD = fabs(D - S2);

    // 10** Median
    double median;
    if (n % 2 == 0)
    {
        median = (x[n / 2 - 1] + x[n / 2]) / 2.0;
    }
    else
    {
        median = x[n / 2];
    }

    // 11** Range
    double R = x[n - 1] - x[0];


    cout << fixed << setprecision(6) << left;
    cout << "\n+--------------------------------+----------------+\n";
    cout << "| " << setw(30) << "Characteristic" << " | " << setw(14) << "Value" << " |\n";
    cout << "+--------------------------------+----------------+\n";
    cout << "| " << setw(30) << "Mathematical expectation" << " | " << setw(14) << M << " |\n";
    cout << "| " << setw(30) << "Sample mean" << " | " << setw(14) << mean << " |\n";
    cout << "| " << setw(30) << "Mean deviation" << " | " << setw(14) << deltaM << " |\n";
    cout << "| " << setw(30) << "Theoretical variance" << " | " << setw(14) << D << " |\n";
    cout << "| " << setw(30) << "Sample variance" << " | " << setw(14) << S2 << " |\n";
    cout << "| " << setw(30) << "Variance deviation" << " | " << setw(14) << deltaD << " |\n";
    cout << "| " << setw(30) << "Sample median" << " | " << setw(14) << median << " |\n";
    cout << "| " << setw(30) << "Sample range" << " | " << setw(14) << R << " |\n";
    cout << "+--------------------------------+----------------+\n";

    // 14** Maximum distribution deviation
    double Dn = 0;

    // Export for Desmos
    ofstream distFile("distribution.txt");
    if (!distFile)
    {
        cerr << "Cannot open distribution.txt" << endl;
        return 1;
    }
    distFile << fixed << setprecision(12);
    cout << "\nDistribution functions\n";
    cout << "+--------------+--------------+--------------+\n";
    cout << "| " << setw(12) << "x"
        << " | " << setw(12) << "F(x)"
        << " | " << setw(12) << "Fn(x)" << " |\n";
    cout << "+--------------+--------------+--------------+\n";

    for (int i = 0; i < n; i++)
    {
        double Fx = F(x[i], sigma);
        double Fnx = Fn(x[i], x, n);
        distFile << x[i] << '\t' << Fx << '\t' << Fnx << '\n';

        double Dplus = (double)(i + 1) / n - Fx;
        double Dminus = Fx - (double)i / n;
        if (Dplus > Dn) Dn = Dplus;
        if (Dminus > Dn) Dn = Dminus;

        cout << "| " << setw(12) << x[i]
            << " | " << setw(12) << Fx
            << " | " << setw(12) << Fnx << " |\n";
    }
    cout << "+--------------+--------------+--------------+\n";
    cout << "\nMaximum deviation Dn = " << Dn << endl;

    distFile.close();
    if (!distFile)
    {
        cerr << "Cannot save distribution.txt" << endl;
        return 1;
    }

    // 16** Histogram
    int m;
    cout << "Enter number of intervals: ";
    cin >> m;
    if (!cin || m <= 0)
    {
        cout << "Error!" << endl;
        return 1;
    }

    double h = x[n - 1] / m;
    int pos = 0;
    double area = 0;

    // 17** Maximum histogram deviation
    double maxDev = 0;

    ofstream histFile("histogram.txt");
    if (!histFile)
    {
        cerr << "Cannot open histogram.txt" << endl;
        return 1;
    }
    histFile << fixed << setprecision(12);

    cout << "\nHistogram, h = " << h << endl;
    cout << setw(12) << "Left" << setw(12) << "Right"
        << setw(12) << "z" << setw(8) << "nj"
        << setw(12) << "f(z)" << setw(12) << "Height"
        << setw(12) << "Deviation" << endl;

    for (int i = 0; i < m; i++)
    {
        double a = i * h;
        double b = (i + 1) * h;
        if (i == m - 1) b = x[n - 1];
        double z = (a + b) / 2.0;

        int nj = 0;
        while (pos < n && (x[pos] < b || i == m - 1))
        {
            nj++;
            pos++;
        }

        double height = nj / (n * h);
        area += height * h;

        double density = f(z, sigma);
        histFile << z << '\t' << density << '\t' << height << '\n';

        double deviation = fabs(height - density);
        if (deviation > maxDev)
        {
            maxDev = deviation;
        }

        cout << setw(12) << a << setw(12) << b
            << setw(12) << z << setw(8) << nj
            << setw(12) << density << setw(12) << height
            << setw(12) << deviation << endl;
    }

    cout << "Total count = " << pos << endl;
    cout << "Histogram area = " << area << endl;
    cout << "Maximum histogram deviation = " << maxDev << endl;
    histFile.close();
    if (!histFile)
    {
        cerr << "Cannot save histogram.txt" << endl;
        return 1;
    }
    cout << "Saved: distribution.txt and histogram.txt" << endl;

    // Task 3
    // 18** Null and alternative hypotheses
    cout << "\nPearson chi-square test\n";
    cout << "H0: X follows the Rayleigh distribution with sigma = "
        << sigma << endl;
    cout << "H1: X has a different distribution." << endl;

    // 19** Equal-probability intervals
    if (n < 10)
    {
        cout << "Pearson test needs at least 10 observations." << endl;
        return 0;
    }

    int k;
    cout << "Enter k (2 to " << n / 5 << "): ";
    cin >> k;

    if (!cin || k < 2 || k > n / 5)
    {
        cerr << "Invalid k. Choose k >= 2 and n/k >= 5." << endl;
        return 1;
    }
    // 24** Significance level
    double alpha;

    cout << "Enter alpha (e.g. 0.05): ";
    cin >> alpha;

    if (!cin || alpha <= 0.0 || alpha >= 1.0)
    {
        cerr << "Invalid alpha." << endl;
        return 1;
    }
    vector<double> edges(k - 1);

    for (int i = 0; i < k - 1; i++)
    {
        double p = (double)(i + 1) / k;
        edges[i] = sigma * sqrt(-2.0 * log(1.0 - p));
    }

    // 20** Theoretical probabilities
    double q = 1.0 / k;
    double sumQ = 0;

    // 21** Observed and expected frequencies
    double expected = n * q;
    vector<int> observed(k, 0);
    int pearsonPos = 0;
    int totalObserved = 0;
    double R0 = 0;

    cout << "\nPearson intervals" << endl;
    cout << setw(6) << "No." << setw(14) << "Left"
        << setw(14) << "Right" << setw(12) << "q"
        << setw(14) << "Expected" << setw(12) << "Observed"
        << "Contribution" << endl;;

    for (int i = 0; i < k; i++)
    {
        while (pearsonPos < n &&
            (i == k - 1 || x[pearsonPos] < edges[i]))
        {
            observed[i]++;
            pearsonPos++;
        }

        double diff = observed[i] - expected;

        double part = diff * diff / expected;

        R0 += part;

        cout << setw(6) << i + 1;

        if (i == 0)
        {
            cout << setw(14) << "-inf";
        }
        else
        {
            cout << setw(14) << edges[i - 1];
        }

        if (i == k - 1)
        {
            cout << setw(14) << "+inf";
        }
        else
        {
            cout << setw(14) << edges[i];
        }

        cout << setw(12) << q
            << setw(14) << expected
            << setw(12) << observed[i]
            << part << endl;

        sumQ += q;
        totalObserved += observed[i];
    }
    cout << "Sum of probabilities = " << sumQ << endl;
    cout << "Total observed = " << totalObserved << endl;
    cout << "Pearson statistic R0 = " << R0 << endl;
    // 23** Degrees of freedom
    int df = k - 1;
    cout << "Degrees of freedom = " << df << endl;
    // 24** Critical region
    double critical = criticalValue(alpha, df);
    if (critical < 0.0)
    {
        cerr << "Insufficient integration accuracy." << endl;
        return 1;
    }
    cout << "Critical value = " << critical << endl;
    cout << "Critical region: R0 > " << critical << endl;
    // 25** P-value and decision
    double pValue = 1.0 - chiDistribution(R0, df);

    if (pValue < 0.0)
        pValue = 0.0;

    cout << "F_bar(R0) = " << pValue << endl;
    cout << "Alpha = " << alpha << endl;

    if (pValue < alpha)
        cout << "Reject H0." << endl;
    else
        cout << "Do not reject H0." << endl;
    return 0;
}
