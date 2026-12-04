#!/usr/bin/env bash
# Собирает входную папку кейса из распакованного архива организаторов
# «Материалы_после_экспертной_сессии».
#
#   bash make_case.sh ~/Downloads/Материалы_после_экспертной_сессии ~/case
#
# Нужны все файлы архива: структуры, записки химиков, биология, доклиника,
# настройки LC-MS и записка руководителя проекта. Ничего больше не требуется.
set -euo pipefail
SRC=${1:?укажите папку с распакованным архивом}
DST=${2:-./case}

mkdir -p "$DST/synthesis" "$DST/bio_protocols"
cp "$SRC/Химия/Структуры_ISM.sdf"      "$DST/structures.sdf"   # 32 структуры
cp "$SRC/Химия/"ISM*.docx              "$DST/synthesis/"       # 32 записки химиков
cp "$SRC/Биология/"*.xlsx              "$DST/"                 # USP1/UAF1 и MDA-MB-436
cp "$SRC/Доклиника/"*.xlsx             "$DST/"                 # hERG и PK
cp "$SRC/Доклиника/"*.docx \
   "$SRC/Аналитика/LCMS.docx" \
   "$SRC/Руководитель проекта.docx"    "$DST/bio_protocols/"   # методики и указания

echo "готово: $DST"
find "$DST" -type f | sort | sed "s|^$DST|  case|"
