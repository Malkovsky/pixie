#include <gtest/gtest.h>
#include <pixie/map.h>
#include <pixie/map/implementations.h>

#include "../benchmarks/shifted_query_pool.h"

static constexpr uint64_t kSeed = 42;

template <class MapMut>
class MapTest : public ::testing::Test {
 protected:
  std::mt19937_64 rng{kSeed};
};

template <typename T>
void smoke() {
  T map;
  uint64_t val = 239;
  map.put(1, 103);
  map.put(2, 102);
  map.put(1, 101);
  EXPECT_EQ(map.size(), 2);

  EXPECT_TRUE(map.get(1, &val));
  EXPECT_EQ(val, 101);
  EXPECT_TRUE(map.get(2, &val));
  EXPECT_EQ(val, 102);
  EXPECT_FALSE(map.get(3, &val));

  EXPECT_TRUE(map.update(1, 201));
  EXPECT_FALSE(map.update(3, 203));
  EXPECT_EQ(map.size(), 2);
  EXPECT_TRUE(map.get(1, &val));
  EXPECT_EQ(val, 201);
  EXPECT_TRUE(map.get(2, &val));
  EXPECT_EQ(val, 102);
  EXPECT_FALSE(map.get(3, &val));

  map.put_unchecked(3, 203);
  map.put_unchecked(4, 204);

  EXPECT_TRUE(map.erase(1));
  EXPECT_FALSE(map.update(1, 101));
  EXPECT_EQ(map.size(), 3);
  EXPECT_FALSE(map.get(1, &val));
  EXPECT_TRUE(map.get(2, &val));
  EXPECT_EQ(val, 102);
  EXPECT_TRUE(map.get(4, &val));
  EXPECT_EQ(val, 204);
  EXPECT_FALSE(map.get(5, &val));
}

template <typename T>
void multiple() {
  T map, map2;
  printf("goooo\n");
  uint64_t val = 239;
  map.put(1, 103);
  map.put(2, 102);
  map.put(1, 101);
  map2.put(3, 103);
  EXPECT_EQ(map.size(), 2);
  EXPECT_EQ(map2.size(), 1);
  printf("goooo\n");
  EXPECT_TRUE(map.get(1, &val));
  EXPECT_EQ(val, 101);
  EXPECT_TRUE(map.get(2, &val));
  EXPECT_EQ(val, 102);
  EXPECT_FALSE(map.get(3, &val));
  EXPECT_TRUE(map2.get(3, &val));
  EXPECT_EQ(val, 103);
  map = T(16);
  printf("lol\n");
  map.put(5, 105);
  printf("kek\n");
  map.put(6, 106);
  EXPECT_FALSE(map.get(1, &val));
  EXPECT_FALSE(map.get(2, &val));
  EXPECT_FALSE(map.get(3, &val));
  EXPECT_EQ(map.size(), 2);
  EXPECT_TRUE(map.get(5, &val));
  EXPECT_EQ(val, 105);
  EXPECT_TRUE(map.get(6, &val));
  EXPECT_EQ(val, 106);
  EXPECT_TRUE(map2.get(3, &val));
  printf("the end\n");
}

template <typename T>
void random(std::mt19937_64& rng) {
  static constexpr uint64_t kIterations = 1 << 14;
  static constexpr uint64_t kKeyRange = 1 << 7;
  static constexpr int OP_GET = 0;
  static constexpr int OP_PUT = 1;
  static constexpr int OP_UPDATE = 2;
  static constexpr int OP_INSERT = 3;
  static constexpr int OP_ERASE = 4;
  static constexpr int kOps = 5;

  T map(kKeyRange);
  std::unordered_map<uint64_t, uint64_t> ref;
  std::uniform_int_distribution<uint64_t> rnd_key(0, kKeyRange - 1);
  std::uniform_int_distribution<int> rnd_op(0, kOps - 1);

  auto exec = [&](uint64_t key, uint64_t value, int op) {
    switch (op) {
      case OP_GET: {
        auto iter = ref.find(key);
        if (iter == ref.end()) {
          EXPECT_FALSE(map.get(key, &value));
        } else {
          EXPECT_TRUE(map.get(key, &value));
          EXPECT_EQ(iter->second, value);
        }
      } break;

      case OP_PUT: {
        auto [iter, put] = ref.insert({key, value});
        if (!put) {
          iter->second = value;
        }
        map.put(key, value);
      } break;

      case OP_UPDATE: {
        auto iter = ref.find(key);
        if (iter == ref.end()) {
          EXPECT_FALSE(map.update(key, value));
        } else {
          iter->second = value;
          EXPECT_TRUE(map.update(key, value));
        }
      } break;

      case OP_INSERT: {
        auto iter = ref.find(key);
        if (iter != ref.end()) {
          break;
        }
        ref.insert({key, value});
        map.put_unchecked(key, value);
      } break;

      case OP_ERASE:
      case OP_ERASE + 1:
      case OP_ERASE + 2: {
        EXPECT_EQ(ref.erase(key), map.erase(key));
      } break;

      default:
        break;
    }
    EXPECT_EQ(ref.size(), map.size());
  };

  for (uint64_t it = 0; it < kIterations; ++it) {
    int op = rnd_op(rng);
    uint64_t key = rnd_key(rng);
    uint64_t value = kIterations;
    exec(key, value, op);
  }
}

using MapImpls = testing::Types<
#ifdef PIXIE_TPHT_SUPPORT
    pixie::Tpht<true, false>,
    pixie::Tpht<false, false>,
    pixie::Tpht<true, true>,
    pixie::Tpht<false, true>,
#endif
    pixie::UnorderedMap<uint64_t, uint64_t>>;

TYPED_TEST_SUITE(MapTest, MapImpls);

TYPED_TEST(MapTest, Smoke) {
  smoke<TypeParam>();
}

TYPED_TEST(MapTest, Random) {
  random<TypeParam>(this->rng);
}

TYPED_TEST(MapTest, Multiple) {
  multiple<TypeParam>();
}
