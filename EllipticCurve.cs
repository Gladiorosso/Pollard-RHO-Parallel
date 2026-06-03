using System.Numerics;
namespace PollardRHOParallel
{
    public class EllipticCurve
    {
        public BigInteger A;
        public BigInteger B;
        public BigInteger P;

        public EllipticCurve(BigInteger a, BigInteger b, BigInteger p)
        {
            if (p <= 3)
                throw new ArgumentException("Основание группы p должно быть больше 3");
            
            BigInteger D = 4*(BigInteger.Pow(a,3) % p) + 27 * (BigInteger.Pow(b, 2) % p);

            if (D == 0)
                throw new ArgumentException("Эллиптическая кривая вышла Суперсингулярной. Мы такую использовать не будем.");

            A = Mod(a, p);
            B = Mod(b,p);
            P = p;
        }


        public bool IsOnCurve(BigInteger? x, BigInteger? y)
        {
            if (x == null && y == null) // Бесконечно удаленная точка
                return true;

            if (x == null || y == null) // Криво заданная точка
                return false;

            BigInteger left = BigInteger.ModPow(y.Value, 2, P);
            BigInteger right = Mod(BigInteger.ModPow(x.Value, 3, P) + ModMul(x.Value, A) + B, P);
           
            return left == right;
        }


        public static BigInteger Mod(BigInteger x, BigInteger mod)
        {
            BigInteger rest = x % mod;
            if (rest < 0)
            {
                rest += mod;
            }
            return rest;
        }

        public BigInteger ModAdd(BigInteger a, BigInteger b)
        {
            return Mod(a + b, P);
        }

        public BigInteger ModSub(BigInteger a, BigInteger b)
        {
            return Mod(a - b, P);
        }

        public BigInteger ModMul(BigInteger a, BigInteger b)
        {
            return Mod(a * b, P);
        }

        public BigInteger ModPow(BigInteger x, BigInteger e)
        {
            return BigInteger.ModPow(Mod(x, P), e, P);
        }

        public BigInteger ModInverse(BigInteger a)
        {
            a = Mod(a, P);  // Приводим к положительному

            if (a == 0)
                throw new ArgumentException("Невозможно найти обратный элемент для 0");

            BigInteger m0 = P;
            BigInteger y = 0, x = 1;

            if (m0 == 1)
                return 0;

            while (a > 1)
            {
                if (m0 == 0) throw new ArgumentException("P - не является простым. Программа не сможет выполнить работу с таким параметром.");
                BigInteger q = a / m0;
                BigInteger t = m0;

                m0 = a % m0;
                
                a = t;
                t = y;

                y = x - q * y;
                x = t;
            }

            return Mod(x, P);  // Используем Mod() для гарантии
        }
        public override string ToString()
        {
            return $"y^2 = x^3 + {A}*x + {B} (mod {P})";
        }

    }
}
