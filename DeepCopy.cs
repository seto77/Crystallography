// 261217Cl 変更: null 許容の注釈
using System.IO;
using System.Xml.Serialization;

namespace Crystallography
{
    public static class Deep
    {
        //Element element = Deep.Copy<Element>(e);みたいな感じで使う
        public static T Copy<T>(T target)
        {
            // 261230Cl 変更前
            //T result;
            //var b = new XmlSerializer(typeof(T));
            //var mem = new MemoryStream();
            //try
            //{
            //    b.Serialize(mem, target);
            //    mem.Position = 0;
            //    result = (T)b.Deserialize(mem)!;
            //}
            //finally
            //{
            //    mem.Close();
            //}
            //return result;
            // 261230Cl 変更: try / finally を using 宣言に
            var b = new XmlSerializer(typeof(T));
            using var mem = new MemoryStream();
            b.Serialize(mem, target);
            mem.Position = 0;
            return (T)b.Deserialize(mem)!;
        }
    }
}