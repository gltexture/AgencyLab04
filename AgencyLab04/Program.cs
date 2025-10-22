using System;
using System.IO;
using System.Globalization;
using System.Text;

class Program
{
    static void Main(string[] args)
    {
        CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
        double a0 = 2.0;
        double a1 = 1.0;
        double b0 = 1.0;
        double dt = 0.01;
        double tStop = 20.0;

        double[] kList = new double[] { 1.0, 2.5, 5.0 };
        double[] tauList = new double[] { 0.0, 0.6, 1.2, 3.0 };

        string outDir = "results_x_vs_tau";
        if (!Directory.Exists(outDir))
        {
            Directory.CreateDirectory(outDir);
        }

        Console.WriteLine("run");
        for (int ik = 0; ik < kList.Length; ik++)
        {
            double k = kList[ik];
            Console.WriteLine("k = " + k);

            int n = (int)Math.Ceiling(tStop / dt) + 1;
            double[] tArr = new double[n];
            for (int i = 0; i < n; i++)
            {
                tArr[i] = i * dt;
            }

            double[][] resultsX = new double[tauList.Length][];
            for (int itau = 0; itau < tauList.Length; itau++)
            {
                double tau = tauList[itau];
                var sim = Simulate(a0, a1, b0, k, tau, dt, tStop);
                resultsX[itau] = sim.X;
                Console.WriteLine("  tau = " + tau);
            }

            string fileName = Path.Combine(outDir, "x_vs_tau_k" + FormatDouble(k) + ".csv");
            using (var sw = new StreamWriter(fileName, false, Encoding.UTF8))
            {
                sw.Write("t");
                for (int itau = 0; itau < tauList.Length; itau++)
                {
                    sw.Write(",x_tau" + FormatDouble(tauList[itau]));
                }
                sw.WriteLine();
                for (int i = 0; i < n; i++)
                {
                    sw.Write(tArr[i].ToString("G", CultureInfo.InvariantCulture));
                    for (int itau = 0; itau < tauList.Length; itau++)
                    {
                        sw.Write("," + resultsX[itau][i].ToString("G", CultureInfo.InvariantCulture));
                    }
                    sw.WriteLine();
                }
            }
            Console.WriteLine("saved: " + fileName);
        }
        Console.WriteLine("dir: " + outDir);
    }

    class Result
    {
        public double[] Time;
        public double[] X;
    }

    static Result Simulate(double a0, double a1, double b0, double k, double tau, double dt, double tStop)
    {
        int n = (int)Math.Ceiling(tStop / dt) + 1;
        double[] t = new double[n];
        for (int i = 0; i < n; i++)
        {
            t[i] = i * dt;
        }

        double[] x = new double[n];
        double[] v = new double[n];
        double[] u = new double[n];
        x[0] = 0.0;
        v[0] = 0.0;

        for (int i = 0; i < n - 1; i++)
        {
            double ti = t[i];
            double tDel = ti - tau;
            double xDel = 0.0;

            if (tDel <= 0.0)
            {
                xDel = 0.0;
            }
            else
            {
                int j = (int)Math.Floor(tDel / dt);
                if (j >= n - 1)
                {
                    xDel = x[n - 1];
                }
                else
                {
                    double tJ = j * dt;
                    double alpha = (tDel - tJ) / dt;
                    if (alpha <= 0)
                    {
                        xDel = x[j];
                    }
                    else if (alpha >= 1)
                    {
                        xDel = x[j + 1];
                    }
                    else
                    {
                        xDel = (1.0 - alpha) * x[j] + alpha * x[j + 1];
                    }
                }
            }

            double g = ti >= 0.0 ? 1.0 : 0.0;
            u[i] = k * (g - xDel);

            double[] y = new double[] { x[i], v[i] };
            double[] k1 = F(a0, a1, b0, y, u[i]);
            double[] k2 = F(a0, a1, b0, new double[] { y[0] + 0.5 * dt * k1[0], y[1] + 0.5 * dt * k1[1] }, u[i]);
            double[] k3 = F(a0, a1, b0, new double[] { y[0] + 0.5 * dt * k2[0], y[1] + 0.5 * dt * k2[1] }, u[i]);
            double[] k4 = F(a0, a1, b0, new double[] { y[0] + dt * k3[0], y[1] + dt * k3[1] }, u[i]);
            double xNext = y[0] + (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0]);
            double vNext = y[1] + (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1]);
            x[i + 1] = xNext;
            v[i + 1] = vNext;
        }

        return new Result { Time = t, X = x };
    }

    static double[] F(double a0, double a1, double b0, double[] y, double u)
    {
        double dx = y[1];
        double dv = -a1 * y[1] - a0 * y[0] + b0 * u;
        return new double[] { dx, dv };
    }

    static string FormatDouble(double v)
    {
        return v.ToString("G", CultureInfo.InvariantCulture).Replace('.', '_');
    }
}
