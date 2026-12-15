"""Factor up to 128 integers below 2^62 into primes, fast in pure Python.

Pipeline:
  1. Deduplicate the batch and strip powers of two with a bit trick.
  2. Batch trial division to 10,000 without a Python loop over every prime
     for every number: G = gcd(product of all odd parts, primorial(10000))
     is the product of exactly those primes <= 10,000 that divide at least
     one number in the batch (the "relevant" primes, ~100 of the 1,229).
     Factoring G (one short loop) gives that list; each number is then
     scanned only against relevant primes, pre-filtered by gcd(n, G) so
     numbers with no small factor skip the scan entirely.
  3. Residuals have no prime factor <= 10,000, so a residual <= 10,000^2
     is prime outright. Larger residuals get a square check (isqrt), a
     deterministic Miller-Rabin test (size-tiered base sets, the 7-base
     set proven for < 2^64 at the top tier), and a cube check. If at
     least 20 composite residuals remain, one more relevant-prime batch
     pass trial-divides them to 50,000 (tables sieved at runtime); the rest
     fall to Pollard's rho with Brent cycle search and batched gcd.

Deterministic: fixed polynomial, fixed bases, no randomness, no writes
except the harness output file.
"""

import os
from math import gcd, isqrt

# Primes <= 10,000 as little-endian uint16, hex encoded (1,229 primes).
_PRIMES_HEX = "02000300050007000b000d001100130017001d001f00250029002b002f0035003b003d004300470049004f00530059006100650067006b006d0071007f00830089008b00950097009d00a300a700ad00b300b500bf00c100c500c700d300df00e300e500e900ef00f100fb00010107010d010f01150119011b0125013301370139013d014b0151015b015d01610167016f0175017b017f0185018d0191019901a301a501af01b101b701bb01c101c901cd01cf01d301df01e701eb01f301f701fd0109020b021d0223022d02330239023b0241024b025102570259025f02650269026b0277028102830287028d0293029502a102a502ab02b302bd02c502cf02d702dd02e302e702ef02f502f9020103050313031d0329032b03350337033b033d034703550359035b035f036d037103730377038b038f039703a103a903ad03b303b903c703cb03d103d703df03e503f103f503fb03fd03070409040f0419041b04250427042d043f044304450449044f0455045d04630469047f0481048b0493049d04a304a904b104bd04c104c704cd04cf04d504e104eb04fd04ff04030509050b051105150517051b05270529052f05510557055d056505770581058f059305950599059f05a705ab05ad05b305bf05c905cb05cf05d105d505db05e705f305fb0507060d06110617061f0623062b062f063d064106470649064d06530655065b06650679067f06830685069d06a106a306ad06b906bb06c506cd06d306d906df06f106f706fb06fd06090713071f072707370745074b074f0751075507570761076d07730779078b078d079d079f07b507bb07c307c907cd07cf07d307db07e107eb07ed07f70705080f081508210823082708290833083f0841085108530859085d085f086908710883089b089f08a508ad08bd08bf08c308cb08db08dd08e108e908ef08f508f908050907091d09230925092b092f093509430949094d094f09550959095f096b0971097709850989098f099b09a309a909ad09c709d909e309eb09ef09f509f709fd09130a1f0a210a310a390a3d0a490a570a610a630a670a6f0a750a7b0a7f0a810a850a8b0a930a970a990a9f0aa90aab0ab50abd0ac10acf0ad90ae50ae70aed0af10af30a030b110b150b1b0b230b290b2d0b3f0b470b510b570b5d0b650b6f0b7b0b890b8d0b930b990b9b0bb70bb90bc30bcb0bcf0bdd0be10be90bf50bfb0b070c0b0c110c250c2f0c310c410c5b0c5f0c610c6d0c730c770c830c890c910c950c9d0cb30cb50cb90cbb0cc70ce30ce50ceb0cf10cf70cfb0c010d030d0f0d130d1f0d210d2b0d2d0d3d0d3f0d4f0d550d690d790d810d850d870d8b0d8d0da30dab0db70dbd0dc70dc90dcd0dd30dd50ddb0de50de70df30dfd0dff0d090e170e1d0e210e270e2f0e350e3b0e4b0e570e590e5d0e6b0e710e750e7d0e870e8f0e950e9b0eb10eb70eb90ec30ed10ed50edb0eed0eef0ef90e070f0b0f0d0f170f250f290f310f430f470f4d0f4f0f530f590f5b0f670f6b0f7f0f950fa10fa30fa70fad0fb30fb50fbb0fd10fd30fd90fe90fef0ffb0ffd0f03100f101f10211025102b1039103d103f1051106910731079107b1085108710911093109d10a310a510af10b110bb10c110c910e710f110f310fd1005110b11151127112d1139114511471159115f11631169116f11811183118d119b11a111a511a711ab11c311c511d111d711e711ef11f511fb110d121d121f12231229122b12311237124112471253125f127112731279127d128f129712af12b312b512b912bf12c112cd12d112df12fd1207130d13191327132d1337134313451349134f1357135d13671369136d137b13811387138b13911393139d139f13af13bb13c313d513d913df13eb13ed13f313f913ff131b1421142f1433143b1445144d1459146b146f14711475148d1499149f14a114b114b714bd14cb14d514e314e71405150b15111517151f15251529152b1537153d154115431549155f15651567156b157d157f1583158f15911597159b15b515bb15c115c515cd15d715f715071609160f161316151619161b162516331639163d1645164f16551669166d166f167516931697169f16a916af16b516bd16c316cf16d316d916db16e116e516eb16ed16f716f91609170f1723172717331741175d17631777177b178d1795179b179f17a517b317b917bf17c917cb17d517e117e917f317f517ff17071813181d18351837183b18431849184d1855186718711877187d187f1885188f189b189d18a718ad18b318b918c118c718d118d718d918df18e518eb18f518fd1815191b19311933194519491951195b1979198119931997199919a319a919ab19b119b519c719cf19db19ed19fd19031a051a111a171a211a231a2d1a2f1a351a3f1a4d1a511a691a6b1a7b1a7d1a871a891a931aa71aab1aad1ab11ab91ac91acf1ad51ad71ae31af31afb1aff1a051b231b251b2f1b311b371b3b1b411b471b4f1b551b591b651b6b1b731b7f1b831b911b9d1ba71bbf1bc51bd11bd71bd91bef1bf71b091c131c191c271c2b1c2d1c331c3d1c451c4b1c4f1c551c731c811c8b1c8d1c991ca31ca51cb51cb71cc91ce11cf31cf91c091d1b1d211d231d351d391d3f1d411d4b1d531d5d1d631d691d711d751d7b1d7d1d871d891d951d991d9f1da51da71db31db71dc51dd71ddb1de11df51df91d011e071e0b1e131e171e251e2b1e2f1e3d1e491e4d1e4f1e6d1e711e891e8f1e951ea11ead1ebb1ec11ec51ec71ecb1edd1ee31eef1ef71efd1e011f0d1f0f1f1b1f391f491f4b1f511f671f751f7b1f851f911f971f991f9d1fa51faf1fb51fbb1fd31fe11fe71feb1ff31fff1f11201b201d20272029202d20332047204d2051205f2063206520692077207d208920a120ab20b120b920c320c520e320e720ed20ef20fb20ff200d2113213521412149214f2159215b215f2173217d21852195219721a121af21b321b521c121c721d721dd21e521e921f121f521fb21032209220f221b22212225222b22312239224b224f2263226722732275227f228522872291229d229f22a322b722bd22db22e122e522ed22f722032309230b23272329232f2333233523452351235323592363236b2383238f239523a723ad23b123bf23c523c923d523dd23e323ef23f323f92305240b241724192429243d24412443244d245f2467246b2479247d247f2485249b24a124af24b524bb24c524cb24cd24d724d924dd24df24f524f724fb240125072513251925272531253d2543254b254f25732581258d25932597259d259f25ab25b125bd25cd25cf25d925e125f725f92505260b260f2615262726292635263b263f264b2653265926652669266f267b26812683268f269b269f26ad26b326c326c926cb26d526dd26ef26f526"
# Product of all primes <= 10,000 (the primorial), hex encoded.
_PRIMORIAL_HEX = "1dcf29f2b1860c4bea4dfa821fc7e38f0beed4d59b3408ff58c66bb21b2c758c7f7e2075a5011bd8244e7e056f5a74c244cbbd11a995980395503d3b2f143911e6c9573e8c385322a64ba44059905202ab85661ec426b084b4353d3f9cd3f69d5039256a9e18dd4ee79144d354c0f3552577defab15b11ab1b1b1b2e354d97d433ef6b5b658a6f67093fe0d07594b978c0a3feb900816da9117b72fcf798114365311acba13bd5e3b4b0727bb0b1af41cae11777e2dd1999fda0e9963a42a43566e4e51988673942a699a1d28f910c105b2e8554da9a54a07bc691fc5a5a073dee773d30645958644cc509ba78c6f3ecc4214e6871728f26ba5f9815d57acac2ea80c90ddcb85a7623dcfb9de3f86f52a254fcc35bc590b60d7b7c042fc18d706124b19e9ce36350140758df8781b499fa96fb415fa9bb07d3bb3f9f403bf615a9b872b25648d19cdea9fc929d9f4a56914496d5c8629c969b468e8ac6d196fcfe1286f8877afd579d6aa3a4f8cf056a8158753578a21a49a4af92df820233831b6fe2b14e765c863c0de31f7f9343bc80c8c4a2f0b81c8d1a0f300c3b2cb1e60771d93a6066a3e953afe74c13e2bce8c81a90e26f8c02fd62e97cb6d6aee8368a0160cc430d4f06ad38f72d213b2d0571f6b6d0536de7c96906784213ccc29fd7f66c09518def64216d08aa9233495148ec6aa35d6be8e03dae39a7cbc3fdf18dad8254f0e30c3c6bd950e1348ca870d0892f3307a1ebd0bf5203f1408327e7ac7ef60e9eafb6b06c4049f76028af618d0996c27d24bff070059ea2601751ef26219e6692754d23f8a2689bfc16b49ac73b5cdbc3a7e5b75f0b035b187541f960b0362196b2d4087b8d2dad1210b042abdc00c098274ef91e3061c78af54081c6d619515c68e0f1db37ecdaba44b6a8381014f7b9dd2215c907a2428e85fe558f8a88a4bd8a89ca70398cc1192326717eb51056b18c4e6b1136a5e439e1e160e8138326d57608edae1d3625d80a4f66848b71a7f54c626efd2a725aaa977fb6d597c563901bcb577bca18f7521f96cf30343e46cd0e98f561d17981117223dd110136530b3c1676cf144ad6e70dcf14cc1c5ff8b89978b54d394d77e42d8301415c650c53d7d897488d5364dfdae96a73907dcaa3650b36e75f6932f9b674202ea6a6ab3cc40e883aea56d4dcd31d5ee368da9bca70b27d1b94ede3971c446950bf80e6504a9de7dd826f6d2be7c121910724fbc8ece9633bb916252089ce7201db5ba954623ecdab08ddf5e9950544514254918dc2a49c567b42db698ea7c2494e1b321851eac1618642d5d02d54729393824355f2b44193ff173ebd181ebae4646d033a00ce65fcadaefee0d621ea9af6d0ee374bed57d3c2924b8887008a4d4b04890079044cb932dce5b079845f2d6e9a3ecdc42602d5a25ce9268b32c8541fa322a8d8bf5a76795a72f29b8dd9d34b0c0cee332ac9115831264b59dbbd32a087df61f085f4cfad765341410e11d5bce76a4430a6a789facc1bfb46dc5412e1fad589c491e0ba4be2f295685af2afcd6d8d49f804aa8bb585dc3d34da2f9d5857134567438d0ab4e62f254c40eab21274931344e6d31c608a4060ef2b6da6e0966ff163b5d26f1f69bea023ac2c1607879baddb116e92ea6cd4ff9376b42ff09c3110f8f7893eb5def1e9cfa8e688070c78178fdb719774d00287afb693ac06596162b41a5bec947ebb13fe1f54fa2c8212d73b46ec39987fa5269a2ce5132fc10a42a75c799499c9590503c00939c305f3fa0e744071dfad63e01c66ee82921f91dd0abaa60bb95507ce8b777053578f392b02d4f8bea970907ab229152dc98112840808c16a27140cb2dc9544ea2fc015c6e99c3fe31b76a218932958fff4e35df3590fb4086ce054c212a4c4f521428fc79b877268490dd1b5f833561ecd9b623723d4f30b488bd1908e81cf571484d7e9c28c472c15d8144efe1332c5beb3f5e10d573e8c0fd15ea1fde15f728ff39f92af4c6e56520f5d45cff480f07b430574813a8cab73d8608a962a8b48e71bc6a0059cff41f1438524da8beb07b0ed4e07ab32e3b00f362d2991f6b7db8c6029f07bb62728391310bb906e2feff20b67612c444f1ec641f42477d4f12a3f87042f00262ef637a96c465c1d32951cf44349a794f66395ebcbc46ec40381f8f3a8605741f3c7849d469e51983a9d09e9dca379d7f4105abb2906342d3fbb7b3a68fa4d6db0ff83efac965af7720b7949c3eb52dd2654165f1430955a0f540dc7b79d3dc2112af74004a7a856ee3d854446f3a4d594ec22486745cd1fbc9f4e36827b491bd9452971d780dc37a8590f2efb03619f7df79497aeb8ef8d1d7af0f576758004d9aa573a5d6571a57097741d4e552c46dec2a4ef0660b7471957fc4da8a780ab3e401eeac9e79a4ef2f72098f16129affdd72db08e38af3a2ee0fcca56242b11d5cf8a76bc1b9ac4c518dde57fb8c53680e0099eb459196197104a4d2649ecf35166"

_primes = None
_primorial = None


def _load_tables():
    global _primes, _primorial
    if _primes is None:
        _primes = memoryview(bytes.fromhex(_PRIMES_HEX)).cast("H")
        _primorial = int(_PRIMORIAL_HEX, 16)
    return _primes, _primorial


def _is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (n odd, no factor <= 1000)."""
    if n < 4294967296:  # < 2^32: bases 2, 7, 61 are proven sufficient
        bases = (2, 7, 61)
    elif n < 3474749660383:  # first six prime bases proven below this
        bases = (2, 3, 5, 7, 11, 13)
    else:  # seven bases proven for every n < 2^64
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard(n):
    """Return a nontrivial factor of composite odd n (Brent's rho)."""
    # Larger gcd batches for large n (long runs: gcd overhead matters),
    # smaller for medium n (overshoot past the collision matters).
    batch_size = 128 if n > 1 << 56 else 32
    c = 1
    y = 2
    while True:
        r = 1
        q = 1
        g = 1
        x = ys = y
        while g == 1:
            x = y
            if r >= 4:  # unrolled: loop overhead is ~5% of a step
                for _ in range(r >> 2):
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
                    y = (y * y + c) % n
            elif r == 2:
                y = (y * y + c) % n
                y = (y * y + c) % n
            else:
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                if r - k >= batch_size:
                    for _ in range(batch_size >> 2):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                else:
                    for _ in range(r - k):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                g = gcd(q, n)
                k += batch_size
            r <<= 1
            if r > 1 << 19:  # unlucky polynomial; restart with a new one
                g = n
                break
        if g == n:
            # Isolate the factor by replaying the last batch step by step.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1
        y += 1


_STAGE2_CACHE = None


def _stage2_tables():
    """Primorial of primes in (10,000, 50,000] and that prime list.

    Built once by a simple sieve; the product tree keeps the big-int
    multiplications balanced so this costs only a few milliseconds,
    and it runs only when stage 2 is actually needed.
    """
    global _STAGE2_CACHE
    if _STAGE2_CACHE is not None:
        return _STAGE2_CACHE
    limit = 50000
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    primes2 = [i for i in range(10001, limit + 1) if sieve[i]]
    level = list(primes2)
    while len(level) > 1:
        level = [
            level[i] * level[i + 1] if i + 1 < len(level) else level[i]
            for i in range(0, len(level), 2)
        ]
    _STAGE2_CACHE = (level[0], primes2)
    return _STAGE2_CACHE


def _stage2_trial(jobs, results):
    """Batch trial division to 50,000 for many composite residuals.

    jobs are [index, m, bound, known_composite] with bound >= 10,000 and
    m composite with no prime factor <= bound. Extracts every prime
    factor in (10,000, 50,000] using the same relevant-prime trick as
    stage 1. Tables are built at runtime by sieving (no binary files:
    the entry must be source text only).
    Returns the jobs that still need work.
    """
    primorial2, primes2 = _stage2_tables()
    level = [job[1] for job in jobs]
    while len(level) > 1:
        level = [
            level[i] * level[i + 1] if i + 1 < len(level) else level[i]
            for i in range(0, len(level), 2)
        ]
    g_all = gcd(level[0], primorial2)
    if g_all == 1:
        return jobs  # no factor <= 50,000 anywhere; Pollard as planned
    relevant = []
    g = g_all
    for p in primes2:
        if g % p == 0:
            relevant.append(p)
            g //= p
            if g == 1:
                break
    remaining = []
    for index, m, bound, _known in jobs:
        fac = results[index]
        gg = gcd(m, g_all)
        if gg == 1:
            remaining.append([index, m, bound, True])
            continue
        for p in relevant:
            if gg % p == 0:
                while m % p == 0:
                    m //= p
                    fac.append(p)
                gg //= p
                if gg == 1:
                    break
        if m > 1:
            remaining.append([index, m, 50000, False])
    return remaining


def _process_jobs(jobs, results):
    """Finish factoring residual jobs into results[index] factor lists.

    Each job is [index, m, bound, known_composite]: m has no prime
    factor <= bound. Squares, Miller-Rabin and cubes are resolved
    first; composite leftovers go to Pollard, except that a large
    pile of them first gets one batch trial-division pass to 50,000
    (cheaper than dozens of Pollard runs hunting 10k-50k factors,
    and skipped entirely on prime-heavy or hard-semiprime tests).
    """
    stack = jobs
    stage2_done = False
    while stack:
        composites = []
        while stack:
            index, m, bound, known = stack.pop()
            if m == 1:
                continue
            if m <= bound * bound:
                results[index].append(m)
                continue
            root = isqrt(m)
            if root * root == m:
                stack.append([index, root, bound, False])
                stack.append([index, root, bound, False])
                continue
            if not known and _is_prime(m):
                results[index].append(m)
                continue
            # Perfect cube check (higher powers would have a base
            # <= bound, already excluded): float cube root is
            # accurate to well under 1 at this size.
            cand = round(m ** (1.0 / 3.0))
            for r in (cand - 1, cand, cand + 1):
                if r > 1 and r * r * r == m:
                    stack.extend(([index, r, bound, False],) * 3)
                    break
            else:
                composites.append([index, m, bound, True])
        if not composites:
            break
        eligible = [j for j in composites if j[2] >= 10000]
        if not stage2_done and len(eligible) >= 20:
            stage2_done = True
            rest = _stage2_trial(eligible, results)
            if rest is not None:
                stack.extend(rest)
                stack.extend(j for j in composites if j[2] < 10000)
                continue
        for index, m, bound, _known in composites:
            d = _pollard(m)
            stack.append([index, d, bound, False])
            stack.append([index, m // d, bound, False])


def _factor_batch(nums):
    """Factor a list of ints >= 2; return list of sorted factor lists."""
    primes, primorial = _load_tables()
    # Strip powers of two.
    odd = []
    results = []
    for n in nums:
        v = (n & -n).bit_length() - 1
        results.append([2] * v)
        odd.append(n >> v)
    if len(nums) < 24:
        # Small batch: direct trial division to 1,000 per number is
        # cheaper than the batch-gcd setup.
        bound = 1000
        small = primes[:168]
        jobs = []
        for i, m in enumerate(odd):
            fac = results[i]
            for p in small:
                if p == 2:
                    continue
                if m % p == 0:
                    while m % p == 0:
                        m //= p
                        fac.append(p)
                    if m == 1:
                        break
            if m > 1:
                jobs.append([i, m, bound, False])
        _process_jobs(jobs, results)
        for fac in results:
            fac.sort()
        return results
    # Batch trial division to 10,000 via relevant primes.
    bound = 10000
    prod = 1
    level = odd
    while len(level) > 1:
        level = [
            level[i] * level[i + 1] if i + 1 < len(level) else level[i]
            for i in range(0, len(level), 2)
        ]
    prod = level[0]
    g_all = gcd(prod, primorial)
    relevant = []
    g = g_all
    for p in primes:
        if p == 2:
            continue
        if g % p == 0:
            relevant.append(p)
            g //= p
            if g == 1:
                break
    jobs = []
    for i, m in enumerate(odd):
        fac = results[i]
        if m > 1:
            gg = gcd(m, g_all)
            if gg > 1:
                for p in relevant:
                    if gg % p == 0:
                        while m % p == 0:
                            m //= p
                            fac.append(p)
                        gg //= p
                        if gg == 1:
                            break
            if m > 1:
                jobs.append([i, m, bound, False])
    _process_jobs(jobs, results)
    for fac in results:
        fac.sort()
    return results


def factor_all(nums):
    """Factor each n in nums (2 <= n < 2^62); duplicates factored once."""
    uniq = list(dict.fromkeys(nums))
    factored = _factor_batch(uniq)
    cache = dict(zip(uniq, factored))
    return [cache[n] for n in nums]


def solve():
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        nums = list(map(int, data.split()))
        out = "\n".join(
            " ".join(map(str, fac)) for fac in factor_all(nums[1:1 + nums[0]])
        )
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(out + "\n")
    else:
        # Local sample mode: stdin -> stdout (graders always use /input).
        import sys

        nums = list(map(int, sys.stdin.buffer.read().split()))
        if nums:
            sys.stdout.write(
                "\n".join(
                    " ".join(map(str, fac))
                    for fac in factor_all(nums[1:1 + nums[0]])
                )
                + "\n"
            )


if __name__ == "__main__":
    solve()
