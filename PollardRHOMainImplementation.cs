using System.Collections.Concurrent;
using System.Numerics;
using System.Security.Cryptography;

namespace PollardRHOParallel
{
    public class ParallelPollardRho
    {
        private readonly EllipticCurve _curve;
        private readonly EllipticCurvePoint _pointP;
        private readonly EllipticCurvePoint _pointQ;
        private readonly BigInteger _order;
        private readonly int _numThreads;

        private ConcurrentDictionary<EllipticCurvePoint, PollardPoint> _distinguishedPoints;

        private PollardPoint _solution;
        private volatile bool _found;

        private readonly int _distinguishedPointMask;
        private readonly int _hashBits;
        private readonly int _hashMod;
        private readonly long _startIter;

        // Для отслеживания статистики перезапусков
        private ConcurrentDictionary<int, (int, int)> _restartCounts;

        public ParallelPollardRho(EllipticCurve curve, EllipticCurvePoint p, EllipticCurvePoint q, BigInteger order, int iterations, int numThreads = 2, int PointMask = 0x3FFF)
        {
            _curve = curve;
            _pointP = p;
            _pointQ = q;
            _order = order;
            _numThreads = numThreads;

            _distinguishedPoints = new ConcurrentDictionary<EllipticCurvePoint, PollardPoint>();
            _found = false;
            _restartCounts = new ConcurrentDictionary<int, (int, int)>();
            //_logs = new ConcurrentDictionary<BigInteger, BigInteger>();

            _distinguishedPointMask = PointMask;
            _hashBits = (int)Math.Log2(PointMask + 1);
            _hashMod = 1 << _hashBits;
            _startIter = iterations;
        }

        // Итерационная функция с уникальностью для каждого потока
        private PollardPoint IterateFunction(PollardPoint current, int threadId)
        {


            if (current.Point.IsInfinity)
            {
                return new PollardPoint(_pointP, 1, 0);
            }
            // предположим это достаточно случайно распределяющая хэш функция.
            BigInteger hashValue = ((current.Point.X.Value >> _hashBits) ^ current.Point.Y.Value ^ threadId) % _hashMod;

            if (hashValue < _hashMod / 3)
            {
                EllipticCurvePoint newPoint = current.Point + _pointP;
                return new PollardPoint(newPoint, (current.A + 1) % _order, current.B);
            }
            else if (hashValue < 2 * _hashMod / 3)
            {
                EllipticCurvePoint newPoint = current.Point + _pointQ;
                return new PollardPoint(newPoint, current.A, (current.B + 1) % _order);
            }
            else
            {
                EllipticCurvePoint newPoint = current.Point + current.Point;
                return new PollardPoint(newPoint, (2 * current.A) % _order, (2 * current.B) % _order);
            }
        }

        private bool IsDistinguishedPoint(EllipticCurvePoint point)
        {
            if (point.IsInfinity)
                return false;

            return (point.X & _distinguishedPointMask) == 0;
        }

        private bool TryAddDistinguishedPoint(PollardPoint point)
        {
            if (_found)
                return true;

            if (_distinguishedPoints.TryGetValue(point.Point, out PollardPoint existing))
            {
                // Точка уже есть — проверяем, разные ли коэффициенты (a,b)
                if (existing.A == point.A && existing.B == point.B)
                    return false; // Та же самая траектория — коллизии нет

                if (_found)
                    return true;

                // Решаем уравнение: a1 + b1*x ≡ a2 + b2*x (mod order)
                // (b1 - b2)*x ≡ a2 - a1 (mod order)
                BigInteger aDiff = (point.A - existing.A) % _order;
                if (aDiff < 0) aDiff += _order;

                BigInteger bDiff = (existing.B - point.B) % _order;
                if (bDiff < 0) bDiff += _order;

                if (bDiff == 0)
                    return false; // Уравнение вырождается

                // Находим обратный элемент для bDiff
                BigInteger invBDiff = point.Point.Curve.ModInverse(bDiff);

                BigInteger log = (aDiff * invBDiff) % _order;
                if (log < 0) log += _order;

                // Проверяем решение: действительно ли log*P = Q
                EllipticCurvePoint testPoint = _pointP * log;
                if (testPoint.Equals(_pointQ))
                {
                    _solution = new PollardPoint(testPoint, log, 0);
                    _found = true;
                    return true;
                }
            }
            else
            {
                _distinguishedPoints.TryAdd(point.Point, point);
            }
            return false;
        }

        // Генерация случайной начальной точки
        private PollardPoint GenerateRandomStartPoint(RandomNumberGenerator rng, ref byte[] array)
        {
            rng.GetBytes(array);
            BigInteger startA = new BigInteger(array) % _pointP.Curve.P;

            rng.GetBytes(array);
            BigInteger startB = new BigInteger(array) % _pointP.Curve.P;
            if (startA < 0) startA += _order;
            if (startB < 0) startB += _order;

            EllipticCurvePoint startPoint = _pointP * startA + _pointQ * startB;

            return new PollardPoint(startPoint, startA, startB);
        }

        // Рабочий метод для одного потока с перезапусками
        private void WorkerThread(int threadId, CancellationToken token)
        {
            RandomNumberGenerator rng = RandomNumberGenerator.Create();
            byte[] array = new byte[8];
            int restartCount = 0;
            int cycleFoundInSteps = 0;

            while (!token.IsCancellationRequested && !_found)
            {
                restartCount++;
                _restartCounts[threadId] = (restartCount, cycleFoundInSteps);

                // Генерируем новую начальную точку
                PollardPoint start = GenerateRandomStartPoint(rng, ref array);

                // Алгоритм Флойда: черепаха и заяц
                PollardPoint tortoise = new PollardPoint(start.Point, start.A, start.B);
                PollardPoint hare = new PollardPoint(start.Point, start.A, start.B);

                int stepsInThisRun = 0;
                int maxSteps = Math.Max(20, (int)(_startIter / Math.Max(1.0, Math.Sqrt((double)_distinguishedPoints.Count / 1000.0)))); ; // ограничение на одну траекторию

                while (stepsInThisRun < maxSteps && !token.IsCancellationRequested && !_found)
                {
                    // Черепаха: 1 шаг
                    tortoise = IterateFunction(tortoise, threadId);

                    // Заяц: 2 шага
                    hare = IterateFunction(hare, threadId);
                    hare = IterateFunction(hare, threadId);

                    stepsInThisRun++;

                    // Проверяем отличительные точки
                    if (IsDistinguishedPoint(tortoise.Point))
                    {
                        if (TryAddDistinguishedPoint(tortoise))
                        {
                            return;
                        }
                    }

                    // Проверка на зацикливание
                    if (tortoise.Point.Equals(hare.Point))
                    {
                        cycleFoundInSteps += stepsInThisRun;
                        break;
                    }
                }
            }
        }

        // Основной метод решения
        public (BigInteger, int, int) Solve(TimeSpan? timeout = null)
        {
            _found = false;
            _solution = null;
            _distinguishedPoints.Clear();
            _restartCounts.Clear();

            Console.WriteLine($"=== Starting Parallel Pollard's Rho ===");
            Console.WriteLine($"Group order: {_order}");
            Console.WriteLine($"Number of threads: {_numThreads}");
            Console.WriteLine($"Distinguished point mask: 0x{_distinguishedPointMask:X} ({Math.Log2(_distinguishedPointMask + 1)} bits)");
            Console.WriteLine($"Max steps per trajectory: {_startIter}");
            Console.WriteLine();

            var cts = timeout.HasValue ? new CancellationTokenSource(timeout.Value) : new CancellationTokenSource();
            var tasks = new List<Task>();

            DateTime startTime = DateTime.Now;

            // Запускаем потоки
            for (int i = 0; i < _numThreads; i++)
            {
                int threadId = i;
                tasks.Add(Task.Run(() => WorkerThread(threadId, cts.Token), cts.Token));
            }

            // Поток для мониторинга прогресса
            Task monitorTask = Task.Run(async () =>
            {
                while (!cts.Token.IsCancellationRequested && !_found)
                {
                    await Task.Delay(600000, cts.Token);

                    if (!_found)
                    {
                        var elapsed = DateTime.Now - startTime;
                        Console.WriteLine($"\n--- Progress Report [{elapsed.TotalSeconds:F1}s] ---");
                        Console.WriteLine($"Distinguished points: {_distinguishedPoints.Count}");
                        Console.WriteLine($"Iteration amount {Math.Max(20, (int)(_startIter / Math.Max(1.0, Math.Sqrt((double)_distinguishedPoints.Count / 10000.0))))}");
                        //Console.WriteLine($"Количество уникальных логарифмов {_logs.Count}");

                        foreach (var kvp in _restartCounts.OrderBy(x => x.Key))
                        {
                            Console.WriteLine($"  Thread {kvp.Key}: {kvp.Value.Item1} restarts" +
                                $" and {kvp.Value.Item2} cycles");
                        }
                        Console.WriteLine();
                    }
                }
            }, cts.Token);

            try
            {
                Task.WaitAll(tasks.ToArray());
            }
            catch (AggregateException ex)
            {
                foreach (var inner in ex.InnerExceptions)
                {
                    if (!(inner is OperationCanceledException))
                    {
                        Console.WriteLine($"Error: {inner.Message}");
                    }
                }
            }
            finally
            {
                cts.Cancel();
            }

            var totalTime = DateTime.Now - startTime;

            if (_found && _solution != null)
            {
                Console.WriteLine($"\n=== SUCCESS ===");
                Console.WriteLine($"Total time: {totalTime.TotalSeconds:F3}s");
                Console.WriteLine($"Total distinguished points: {_distinguishedPoints.Count}");
                Console.WriteLine($"Solution: {_solution.A}");
                return (_solution.A, (int)totalTime.TotalSeconds, _distinguishedPoints.Count);
            }

            Console.WriteLine($"\n=== FAILED ===");
            Console.WriteLine($"Total time: {totalTime.TotalSeconds:F3}s");
            Console.WriteLine($"Distinguished points collected: {_distinguishedPoints.Count}");

            throw new TimeoutException($"Failed to find discrete logarithm within the specified time. " +
                                      $"Collected {_distinguishedPoints.Count} distinguished points.");
        }
    }

    public class PollardPoint
    {
        public EllipticCurvePoint Point { get; }
        public BigInteger A { get; } // коэффициент для P
        public BigInteger B { get; } // коэффициент для Q

        public PollardPoint(EllipticCurvePoint point, BigInteger a, BigInteger b)
        {
            Point = point;
            A = a;
            B = b;
        }
        public override bool Equals(object obj)
        {
            if (obj is PollardPoint other)
                return Point.Equals(other.Point);  // ← только точка, не A и B
            return false;
        }

        public override int GetHashCode()
        {
            return Point.GetHashCode();  // ← хеш только от точки
        }

    }
}
