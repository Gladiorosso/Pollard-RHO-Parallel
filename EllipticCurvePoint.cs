using System.Numerics;
namespace PollardRHOParallel
{
    public class EllipticCurvePoint : IEquatable<EllipticCurvePoint>, IComparable<EllipticCurvePoint>
    {
        public EllipticCurve Curve { get; }
        public BigInteger? X { get; }
        public BigInteger? Y { get; }
        public bool IsInfinity { get; }


        public EllipticCurvePoint(EllipticCurve curve, BigInteger? x, BigInteger? y)
        {
            if (curve == null)
            {
                throw new ArgumentNullException("Передали не созданную эллиптическую кривую");
            }

            Curve = curve;

            if (x != null && y != null) // Не Точка бесконечности
            {
                if (x == null || y == null)
                    throw new ArgumentException("Передали плохие параметры точки. Либо обе координаты значимые, либо обе null");

                if (!curve.IsOnCurve(x.Value, y.Value))
                    throw new ArgumentException($"Точка ({x},{y}) не принадлежит кривой {curve}");

                X = EllipticCurve.Mod(x.Value, curve.P); // Мы хотим работать в положительных значениях, т.ч. все координаты будут представлены целыми положительными числами
                Y = EllipticCurve.Mod(y.Value, curve.P);
                IsInfinity = false;
            }
            else
            {
                X = null;
                Y = null;
                IsInfinity = true;
            }
        }

        public static EllipticCurvePoint Infinity(EllipticCurve curve)
        {
            return new EllipticCurvePoint(curve, null, null);
        }

        public BigInteger Order() // метод заглушка. Требуется алгоритм Шуфа за хотя бы Log^8(n).
        {
            if (IsInfinity)
                return BigInteger.One;

            EllipticCurvePoint current = this;
            BigInteger maxAttempts = Curve.P * 2; // Ограничение для поиска

            for (BigInteger k = 1; k <= maxAttempts; k++)
            {
                if (current.IsInfinity)
                    return k;
                current = current + this;
            }

            return BigInteger.MinusOne; // Порядок не найден
        }


        public static EllipticCurvePoint operator -(EllipticCurvePoint point)
        {
            if (point == null)
                throw new ArgumentNullException($"Была передана неинициализированная точка {nameof(point)}");

            if (point.IsInfinity)
                return Infinity(point.Curve);

            return new EllipticCurvePoint(point.Curve, point.X.Value,
                              EllipticCurve.Mod(-point.Y.Value, point.Curve.P));
        }

        public static EllipticCurvePoint operator +(EllipticCurvePoint p1, EllipticCurvePoint p2)
        {
            if (p1 == null || p2 == null)
                throw new ArgumentNullException("Были получены неинициализированные точки! Проверьте правильность работы программы.");

            if (p1.Curve != p2.Curve)
                throw new InvalidOperationException("Точки должны принадлежать одной кривой!");

            // Случаи с бесконечно удаленной точкой
            if (p1.IsInfinity) return p2;
            if (p2.IsInfinity) return p1;

            // Если точки противоположны: P + (-P) = O
            BigInteger negativeY2 = EllipticCurve.Mod(-p2.Y.Value, p1.Curve.P);
            if (p1.X.Value == p2.X.Value && p1.Y.Value == negativeY2)
            {
                return Infinity(p1.Curve);
            }

            BigInteger p = p1.Curve.P;
            BigInteger lambda;

            if (!p1.Equals(p2))
            {
                // Сложение разных точек: P + Q, где P ≠ Q
                // λ = (y2 - y1) / (x2 - x1) (mod p)
                BigInteger numerator = p1.Curve.ModSub(p2.Y.Value, p1.Y.Value);
                BigInteger denominator = p1.Curve.ModSub(p2.X.Value, p1.X.Value);

                if (denominator == 0)
                    throw new InvalidOperationException("Знаменатель равен 0");

                BigInteger inverseDenominator = p1.Curve.ModInverse(denominator);
                lambda = p1.Curve.ModMul(numerator, inverseDenominator);
            }
            else
            {
                // Удвоение точки: P + P = 2P
                // λ = (3*x1^2 + a) / (2*y1) (mod p)
                if (p1.Y.Value == 0) //допустим.
                {
                    // Точка порядка 2: P = -P, следовательно 2P = O
                    return Infinity(p1.Curve);
                }


                BigInteger numerator = p1.Curve.ModAdd(
                    p1.Curve.ModMul(3, BigInteger.ModPow(p1.X.Value, 2, p)), p1.Curve.A);
                BigInteger denominator = p1.Curve.ModMul(2, p1.Y.Value);

                if (denominator == 0)
                    throw new InvalidOperationException("Знаменатель равен 0 при удвоении");

                BigInteger inverseDenominator = p1.Curve.ModInverse(denominator);
                lambda = p1.Curve.ModMul(numerator, inverseDenominator);
            }

            // Вычисление координат результирующей точки
            BigInteger x3 = p1.Curve.ModSub(
                p1.Curve.ModSub(BigInteger.ModPow(lambda, 2, p), p1.X.Value),
                p2.X.Value);

            BigInteger y3 = p1.Curve.ModSub(
                p1.Curve.ModMul(lambda, p1.Curve.ModSub(p1.X.Value, x3)),
                p1.Y.Value);

            return new EllipticCurvePoint(p1.Curve, x3, y3);
        }

        public static EllipticCurvePoint operator -(EllipticCurvePoint p1, EllipticCurvePoint p2)
        {
            if (p1 == null || p2 == null)
                throw new ArgumentNullException("Были получены неинициализированные точки! Проверьте правильность работы программы.");

            return p1 + (-p2);
        }

        public static EllipticCurvePoint operator *(BigInteger scalar, EllipticCurvePoint point)
        {
            if (point == null)
                throw new ArgumentNullException(nameof(point));

            if (point.IsInfinity)
                return Infinity(point.Curve);

            if (scalar < 0)
                return BigInteger.Abs(scalar) * (-point);

            if (scalar == 0)
                return Infinity(point.Curve);

            EllipticCurvePoint result = Infinity(point.Curve);
            EllipticCurvePoint addend = point;


            while (scalar > 0) // Алгоритм быстрого сложения. (Алгоритм удвоения (Double-and-Add)
            {
                if ((scalar & 1) == 1)
                    result = result + addend; // Суммируем, если бит числа единичка.

                addend = addend + addend; // Удвоение
                scalar >>= 1;
            }

            return result;
        }

        public static EllipticCurvePoint operator *(EllipticCurvePoint point, BigInteger scalar) // У нас коммутативность по умножению на скаляр
        {
            return scalar * point;
        }


        public bool Equals(EllipticCurvePoint other)
        {
            if (other is null || this is null) return false;
            if (other.IsInfinity || IsInfinity) return false;
            return X == other.X && Y == other.Y;
        }

        public override bool Equals(object obj)
        {
            return Equals(obj as EllipticCurvePoint);
        }

        public override int GetHashCode()
        {
            return HashCode.Combine(Curve, X, Y, IsInfinity);
        }

        public static bool operator ==(EllipticCurvePoint left, EllipticCurvePoint right)
        {
            return left.Equals(right);
        }

        public static bool operator !=(EllipticCurvePoint left, EllipticCurvePoint right)
        {
            return !(left == right);
        }

        public override string ToString()
        {
            return IsInfinity ? "Point(infinity)" : $"Point({X}, {Y})";
        }

        public int CompareTo(EllipticCurvePoint? other)
        {
            if (this.X > other.X) return 1;
            if (this.X < other.X) return -1;
            else
            {
                if (this.Y > other.Y) return 1;
                else if (this.Y < other.Y) return -1;
                else return 0;
            }
        }
    }
}
