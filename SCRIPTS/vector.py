import math
class Vector:
    class Angle:
        def __init__(self, angle, name):
            self.angle = angle
            self.name = name
            self.string_name = ''.join(self.name)
    def __init__(self, x, y, z, name):
        self.x = x
        self.y = y
        self.z = z
        self.name = name
        self.string_name = ''.join(self.name)
        self.magnitude = (x**2+y**2+z**2)**0.5
        self.components = [x, y, z]
    def dot_product(self, vector2):
        dot_product = 0
        for i in range(3):
            dot_product += self.components[i]*vector2.components[i]
        return dot_product
    def test_vector(self):
        return (self.magnitude, self.z)
    def cross_product(self, vector2):
        self.cross_product = Vector(self.y*vector2.z - self.z*vector2.y, -1*(self.x*vector2.z-self.z*vector2.x), self.x*vector2.y - self.y*vector2.x, self.name+vector2.name)
        return self.cross_product
    def angle(self, vector2):
        self.top = self.dot_product(vector2)
        self.bottom = self.magnitude*vector2.magnitude
        self.fraction = self.top/self.bottom
        self.angle = self.Angle(math.acos(self.fraction), self.name[0:2] + vector2.name[-2:])
        return self.angle


#vector1 = Vector(1,0,12, 'test')
#vector2 = Vector(1,23,3, 'test2')
