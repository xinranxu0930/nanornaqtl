#!/bin/bash
set -e

PACKAGE_NAME="nanornaqtl"
PYTHON_VERSIONS=("3.9" "3.10" "3.11")

# 清理旧的构建产物
rm -rf dist/ build/ src/*.egg-info

for PY_VER in "${PYTHON_VERSIONS[@]}"; do
    ENV_NAME="${PACKAGE_NAME}_build_${PY_VER//\./_}"
    echo "========================================="
    echo "Building for Python ${PY_VER} (env: ${ENV_NAME})"
    echo "========================================="

    # 创建mamba环境（如果已存在则跳过）
    if ! mamba env list | grep -q "^${ENV_NAME} "; then
        mamba create -n "${ENV_NAME}" python="${PY_VER}" -y -q
    fi

    # 激活环境并安装build工具
    eval "$(mamba shell.bash hook)"
    mamba activate "${ENV_NAME}"

    pip install setuptools wheel build -q

    # 构建wheel
    python -m build --wheel --no-isolation

    # 清理build目录（为下一个版本准备）
    rm -rf build/ src/*.egg-info

    mamba deactivate
    echo "Done: Python ${PY_VER}"
    echo ""
done

echo "========================================="
echo "All wheels built:"
ls -la dist/*.whl
echo "========================================="
echo "Upload with: twine upload --repository testpypi dist/*"