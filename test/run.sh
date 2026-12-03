SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
LIB_PATH="$SCRIPT_DIR/../build/lib"
LIB_ABS_PATH=$(readlink -f "$LIB_PATH")
export LD_LIBRARY_PATH="$LIB_ABS_PATH:${LD_LIBRARY_PATH:-}"
# 捕获并回显测试程序输出（含 diff/tol 等判定依据）
output=$(./test_solver < input)
echo "$output"
# 以用例内 “end test ... PASSED” 与汇总行 “1 tests ran, 1 tests PASSED” 共 2 处 PASSED 作为通过条件
success=$(echo "$output" | grep -oi 'PASSED' | wc -l)
if [ "$success" -eq 2 ]; then
    echo "1 tests ran, 1 tests PASSED, 0 tests FAILED"
else
    echo "1 tests ran, 1 tests FAILED, 0 tests PASSED"
fi
